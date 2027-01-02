//! Private file-integrity and locking operations for the Suite Fortran applications.
//!
//! Callers retain all path and output buffers. Digest calls return 0 on success
//! or 1 on failure. A successful lock call transfers one owned POSIX descriptor
//! to the caller, which returns it to the unlock call.

use sha2::{Digest, Sha256};
use std::ffi::{CStr, OsStr, c_char};
use std::fs::{File, OpenOptions};
use std::io::{self, BufReader, Read, Seek, SeekFrom};
use std::os::fd::{FromRawFd, IntoRawFd, RawFd};
use std::os::unix::ffi::OsStrExt;

/// Write the file's SHA-256 as 64 lowercase ASCII bytes and return zero on success.
///
/// # Safety
///
/// `path` must be readable through its NUL terminator and remain unchanged
/// during the call. `digest` must point to 64 writable bytes, disjoint from
/// `path` and exclusively accessible for the write.
#[unsafe(no_mangle)]
unsafe extern "C" fn grasp_file_sha256(path: *const c_char, digest: *mut u8) -> i32 {
    // SAFETY: The caller provides a readable, immutable C string for this call.
    let path = OsStr::from_bytes(unsafe { CStr::from_ptr(path) }.to_bytes());
    let Ok(mut file) = File::open(path) else {
        return 1;
    };
    let mut hash = Sha256::new();
    if io::copy(&mut file, &mut hash).is_err() {
        return 1;
    }
    let encoded = format!("{:x}", hash.finalize());
    // SAFETY: SHA-256 formats to 64 hex bytes in local storage. The caller
    // provides 64 writable bytes disjoint from that storage.
    unsafe { digest.copy_from_nonoverlapping(encoded.as_ptr(), 64) };
    0
}

const RCI_SERIAL: &[u8; 8] = b"RCI-SER3";
const RCI_MPI: &[u8; 8] = b"RCI-MPI3";

// Same six little-endian words as angular_screening::ci_identity. Never
// normalize the numerical rules when comparing different MPI layouts.
const RCI_RULES: [u64; 6] = [
    2,
    15,
    0.0_f64.to_bits(),
    1.0e-12_f64.to_bits(),
    7, // Matrix screening and Breit Z reciprocal normalization.
    1.0e-12_f64.to_bits(),
];

/// Canonicalize the execution layout only for the cross-run physics digest.
fn rci_header_digest(mut file: File) -> io::Result<String> {
    let mut signature = [0; RCI_SERIAL.len()];
    file.read_exact(&mut signature)?;
    if &signature != RCI_SERIAL && &signature != RCI_MPI {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid CI restart signature",
        ));
    }
    let mut identity = [0; 100];
    file.read_exact(&mut identity)?;
    // The 64-byte basis digest and five i32 fields precede the 128-bit run ID.
    if (&signature == RCI_MPI) != identity[84..100].iter().any(|&byte| byte != 0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "CI restart layout and run ID disagree",
        ));
    }
    let mut rules = [0; 48];
    file.read_exact(&mut rules)?;
    for (bytes, word) in rules.chunks_exact(8).zip(RCI_RULES) {
        if bytes != word.to_le_bytes() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "unsupported CI numerical identity",
            ));
        }
    }
    identity[84..100].fill(0);
    let mut hash = Sha256::new();
    hash.update(RCI_SERIAL);
    hash.update(identity);
    hash.update(rules);
    io::copy(&mut file, &mut hash)?;
    Ok(format!("{:x}", hash.finalize()))
}

/// # Safety
/// `path` must be a live NUL-terminated C string and `digest` a disjoint 64-byte writable buffer.
#[unsafe(no_mangle)]
unsafe extern "C" fn grasp_rci_header_sha256(path: *const c_char, digest: *mut u8) -> i32 {
    // SAFETY: Both pointers satisfy the caller contract for the duration of this call.
    let path = OsStr::from_bytes(unsafe { CStr::from_ptr(path) }.to_bytes());
    let Ok(encoded) = File::open(path).and_then(rci_header_digest) else {
        return 1;
    };
    unsafe { digest.copy_from_nonoverlapping(encoded.as_ptr(), 64) };
    0
}

/// Compute per-owner digests from the header digest followed by each owner's
/// round-robin rows. The root also hashes the original file bytes in the same pass.
/// A worker reads the common header and its own rows, including on a node-local replica.
fn hash_block_rows(
    file: &mut File,
    header_bytes: u64,
    offsets: &[i64],
    entry_bytes: u32,
    owners: usize,
    owner: Option<usize>,
    digests: &mut [u8],
) -> io::Result<Option<String>> {
    let invalid = || io::Error::from(io::ErrorKind::InvalidData);
    let byte_offset = |end: i64| {
        u64::try_from(end)
            .ok()?
            .checked_mul(u64::from(entry_bytes))?
            .checked_add(header_bytes)
    };
    if offsets.first() != Some(&0)
        || byte_offset(*offsets.last().ok_or_else(invalid)?) != Some(file.metadata()?.len())
    {
        return Err(invalid());
    }
    // Coalesce small sequential rows on the root. Workers must not prefetch other ranks' data.
    let capacity = if owner.is_none() { 65536 } else { 1 };
    let mut reader = BufReader::with_capacity(capacity, file);
    let mut header = Sha256::new();
    if io::copy(&mut reader.by_ref().take(header_bytes), &mut header)? != header_bytes {
        return Err(invalid());
    }
    let mut whole = header.clone();
    let mut initial = Sha256::new();
    initial.update(header.finalize());
    let mut hashes = vec![initial; if owner.is_some() { 1 } else { owners }];
    let mut buffer = [0u8; 65536];
    for row in
        (owner.unwrap_or(0)..offsets.len() - 1).step_by(if owner.is_some() { owners } else { 1 })
    {
        let start = byte_offset(offsets[row]).ok_or_else(invalid)?;
        let end = byte_offset(offsets[row + 1]).ok_or_else(invalid)?;
        let mut remaining = end.checked_sub(start).ok_or_else(invalid)?;
        if remaining == 0 {
            continue;
        }
        let slot = if owner.is_some() {
            reader.seek(SeekFrom::Start(start))?;
            0
        } else {
            row % owners
        };
        while remaining > 0 {
            let bytes = remaining.min(buffer.len() as u64) as usize;
            let data = &mut buffer[..bytes];
            reader.read_exact(data)?;
            hashes[slot].update(&*data);
            if owner.is_none() {
                whole.update(&*data);
            }
            remaining -= bytes as u64;
        }
    }
    for (hash, output) in hashes.into_iter().zip(digests.chunks_exact_mut(32)) {
        output.copy_from_slice(&hash.finalize());
    }
    Ok(owner.is_none().then(|| format!("{:x}", whole.finalize())))
}

/// For `owner == -1`, write one binary SHA-256 per owner and the whole-file hex digest.
/// For a specific owner, write only its binary digest.
///
/// # Safety
/// `path` is a live C string. `offsets` holds `rows + 1` readable i64 values.
/// `digests` has 32 writable bytes per requested owner. `whole` has 64 writable bytes
/// for `owner == -1`. In single-owner mode `whole` is unused and may be null.
/// The buffers used by the call are disjoint and remain valid throughout it.
#[unsafe(no_mangle)]
unsafe extern "C" fn grasp_hash_block_rows(
    path: *const c_char,
    header: i64,
    offsets: *const i64,
    rows: i32,
    entry_bytes: i32,
    owners: i32,
    owner: i32,
    digests: *mut u8,
    whole: *mut u8,
) -> i32 {
    if header < 0 || rows < 0 || entry_bytes <= 0 || owners <= 0 || owner < -1 || owner >= owners {
        return 1;
    }
    // SAFETY: The caller provides the path and buffers described by the checked counts.
    let path = OsStr::from_bytes(unsafe { CStr::from_ptr(path) }.to_bytes());
    let offsets = unsafe { std::slice::from_raw_parts(offsets, rows as usize + 1) };
    let count = if owner == -1 { owners as usize } else { 1 };
    let output = unsafe { std::slice::from_raw_parts_mut(digests, 32 * count) };
    let Ok(mut file) = File::open(path) else {
        return 1;
    };
    match hash_block_rows(
        &mut file,
        header as u64,
        offsets,
        entry_bytes as u32,
        owners as usize,
        usize::try_from(owner).ok(),
        output,
    ) {
        Ok(Some(digest)) => {
            // SAFETY: The caller provides 64 writable bytes for the full hex digest.
            unsafe { digest.as_ptr().copy_to_nonoverlapping(whole, 64) };
            0
        }
        Ok(None) => 0,
        Err(_) => 1,
    }
}

/// Acquire a shared lock for zero or an exclusive lock for a nonzero `writing`.
/// Return an owned descriptor on success or `-1` on failure.
///
/// # Safety
///
/// `path` must be readable through its NUL terminator and remain unchanged
/// during the call. The caller takes ownership of a successful result and
/// must return it once to [`grasp_unlock_state_files`].
#[unsafe(no_mangle)]
unsafe extern "C" fn grasp_lock_state_files(path: *const c_char, writing: i32) -> RawFd {
    // SAFETY: The caller provides a readable, immutable C string for this call.
    let path = OsStr::from_bytes(unsafe { CStr::from_ptr(path) }.to_bytes());
    let writing = writing != 0;
    let Ok(file) = OpenOptions::new()
        .read(true)
        .write(writing)
        .create(writing)
        .truncate(false)
        .open(path)
    else {
        return -1;
    };
    let lock_result = if writing {
        file.lock()
    } else {
        file.lock_shared()
    };
    if lock_result.is_err() {
        return -1;
    }
    file.into_raw_fd()
}

/// Close the lock file and release its lock.
///
/// # Safety
///
/// `lock` must be the still-open descriptor returned by a successful
/// [`grasp_lock_state_files`] call. The caller relinquishes ownership and must
/// neither use nor close it after this call.
#[unsafe(no_mangle)]
unsafe extern "C" fn grasp_unlock_state_files(lock: RawFd) {
    // SAFETY: The caller transfers exclusive ownership of a live file descriptor.
    drop(unsafe { File::from_raw_fd(lock) });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CString;
    use std::fs::{self, TryLockError};

    #[test]
    fn rci_physics_digest_normalizes_layout_and_run_id() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("cold-header");
        let mut identity = vec![0u8; 100];
        for word in RCI_RULES {
            identity.extend_from_slice(&word.to_le_bytes());
        }
        let header = |signature: &[u8], identity: &[u8]| [signature, identity, b"radial"].concat();
        let canonical = header(RCI_SERIAL, &identity);
        fs::write(&path, &canonical).unwrap();
        let hash = || rci_header_digest(File::open(&path).unwrap()).unwrap();
        assert_eq!(hash(), format!("{:x}", Sha256::digest(&canonical)));
        fs::write(&path, header(RCI_MPI, &identity)).unwrap();
        assert!(rci_header_digest(File::open(&path).unwrap()).is_err());
        identity[84..100].fill(0xdc);
        fs::write(&path, header(RCI_SERIAL, &identity)).unwrap();
        assert!(rci_header_digest(File::open(&path).unwrap()).is_err());
        fs::write(&path, header(RCI_MPI, &identity)).unwrap();
        assert_eq!(hash(), format!("{:x}", Sha256::digest(&canonical)));
        for offset in [100, 108, 116, 123, 124, 132, 140] {
            let mut wrong = identity.clone();
            wrong[offset] ^= 1;
            fs::write(&path, header(RCI_MPI, &wrong)).unwrap();
            assert!(rci_header_digest(File::open(&path).unwrap()).is_err());
        }
        fs::write(&path, header(RCI_MPI, &identity[..100])).unwrap();
        assert!(rci_header_digest(File::open(&path).unwrap()).is_err());
        identity[80] = 5; // The physical self-energy cutoff precedes the nonce.
        fs::write(&path, header(RCI_MPI, &identity)).unwrap();
        assert_ne!(hash(), format!("{:x}", Sha256::digest(&canonical)));
        identity[80] = 0;
        identity[0] = b'a'; // The basis digest is part of the physical identity.
        fs::write(&path, header(RCI_MPI, &identity)).unwrap();
        assert_ne!(hash(), format!("{:x}", Sha256::digest(&canonical)));
        fs::write(&path, header(b"\x0a\0\0\0ci-restart\x0a\0\0\0", &identity)).unwrap();
        assert!(rci_header_digest(File::open(&path).unwrap()).is_err());
    }

    #[test]
    fn hashes_file_to_exactly_64_bytes() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("state");
        let c_path = CString::new(path.as_os_str().as_bytes()).unwrap();
        let mut digest = [0xa5; 65];
        // SAFETY: The C string is live and the output buffer is independently writable.
        assert_eq!(
            unsafe { grasp_file_sha256(c_path.as_ptr(), digest.as_mut_ptr()) },
            1
        );
        fs::write(path, b"abc").unwrap();
        // SAFETY: The arguments still point to the same live buffers.
        assert_eq!(
            unsafe { grasp_file_sha256(c_path.as_ptr(), digest.as_mut_ptr()) },
            0
        );
        assert_eq!(
            &digest[..64],
            b"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        assert_eq!(digest[64], 0xa5);
    }

    #[test]
    fn block_checksums_follow_rank_owned_rows_and_header() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("block.bin");
        let offsets = [0, 2, 2, 3, 4, 7];
        let payload = b"HdrABCDEFGHIJKLMN";
        fs::write(&path, payload).unwrap();
        let mut digests = [0; 3 * 32];
        let checksum = hash_block_rows(
            &mut File::open(&path).unwrap(),
            3,
            &offsets,
            2,
            3,
            None,
            &mut digests,
        )
        .unwrap();
        assert_eq!(checksum.unwrap(), format!("{:x}", Sha256::digest(payload)));
        let local = |rank| {
            let mut digest = [0; 32];
            hash_block_rows(
                &mut File::open(&path).unwrap(),
                3,
                &offsets,
                2,
                3,
                Some(rank),
                &mut digest,
            )
            .unwrap();
            digest
        };
        for rank in 0..3 {
            assert_eq!(local(rank), digests[32 * rank..32 * (rank + 1)]);
        }
        let mut changed = *payload;
        changed[7] ^= 1; // Row 2 belongs to rank 2. Row 1 is empty.
        fs::write(&path, changed).unwrap();
        assert_eq!(local(0), digests[..32]);
        assert_eq!(local(1), digests[32..64]);
        assert_ne!(local(2), digests[64..]);
        changed[0] ^= 1;
        fs::write(&path, changed).unwrap();
        assert_ne!(local(0), digests[..32]);
    }

    #[test]
    fn shared_and_exclusive_file_locks() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join(".lock");
        let c_path = CString::new(path.as_os_str().as_bytes()).unwrap();
        // SAFETY: The path is a live NUL-terminated string.
        assert_eq!(unsafe { grasp_lock_state_files(c_path.as_ptr(), 0) }, -1);
        assert!(!path.exists());

        // SAFETY: The path is a live NUL-terminated string.
        let exclusive = unsafe { grasp_lock_state_files(c_path.as_ptr(), 1) };
        assert!(exclusive >= 0);
        let other = OpenOptions::new()
            .read(true)
            .write(true)
            .open(&path)
            .unwrap();
        assert!(matches!(
            other.try_lock_shared(),
            Err(TryLockError::WouldBlock)
        ));
        // SAFETY: Return the owned descriptor exactly once.
        unsafe { grasp_unlock_state_files(exclusive) };

        // SAFETY: The path is a live NUL-terminated string.
        let shared = unsafe { grasp_lock_state_files(c_path.as_ptr(), 0) };
        assert!(shared >= 0);
        other.try_lock_shared().unwrap();
        other.unlock().unwrap();
        assert!(matches!(other.try_lock(), Err(TryLockError::WouldBlock)));
        // SAFETY: Return the owned descriptor exactly once.
        unsafe { grasp_unlock_state_files(shared) };
        other.try_lock().unwrap();
    }
}
