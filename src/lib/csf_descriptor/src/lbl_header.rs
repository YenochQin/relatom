//! Verify adjacent csfs-split layers against actual V3 rows, without a pair search.
use crate::descriptor_reader::{DescriptorReader, Orbital, parse_orbital_label};
use anyhow::{Context, Result, ensure};
use sha2::{Digest, Sha256};
use std::path::Path;
use toml::Value;

fn embedding(from: &[Orbital], to: &[Orbital]) -> Result<Vec<usize>> {
    let mut next = 0;
    from.iter()
        .map(|orbital| {
            let index = next
                + to[next..]
                    .iter()
                    .position(|o| o == orbital)
                    .context("LBL orbitals missing or reordered")?;
            next = index + 1;
            Ok(index)
        })
        .collect()
}

// Hash in the splitter's common peel. Empty slots inherit the previous 2K+1.
fn verify_layer(reader: &mut DescriptorReader, layer: &Value, peel: &[Orbital]) -> Result<()> {
    ensure!(reader.zero_order_counts().is_none(), "zero-first LBL layer");
    let slots = embedding(&reader.orbitals()[reader.core_count()..], peel)?;
    let width = reader.layout().descriptor_row_channel_count();
    let mut canonical = vec![0u8; 4 * peel.len() + 2];
    let mut batch = Vec::new();
    let mut output = 0;
    for (origin, block) in layer
        .get("blocks")
        .and_then(Value::as_array)
        .context("missing LBL blocks")?
        .iter()
        .enumerate()
    {
        let rows = block
            .get("rows")
            .and_then(Value::as_integer)
            .and_then(|n| u64::try_from(n).ok())
            .context("missing LBL row count")?;
        let parent = block
            .get("parent_rows")
            .and_then(Value::as_integer)
            .and_then(|n| u64::try_from(n).ok())
            .context("missing LBL prefix length")?;
        ensure!(
            block.get("source_block").and_then(Value::as_integer) == Some(origin as i64)
                && parent <= rows,
            "invalid LBL source block"
        );
        let mut hash = Sha256::new();
        if rows == 0 {
            ensure!(
                block.get("output_block").is_none(),
                "invalid empty LBL block"
            );
        } else {
            ensure!(
                block.get("output_block").and_then(Value::as_integer) == Some(output as i64)
                    && reader.block_lengths().get(output) == Some(&rows),
                "invalid LBL output block"
            );
            reader.select_block(output)?;
            output += 1;
        }
        let mut count = 0;
        let mut prefix = hash.clone();
        while count < rows {
            ensure!(reader.read_batch(&mut batch)? > 0, "short LBL block");
            for row in batch.chunks_exact(width) {
                let mut next = 0;
                let mut coupling = 1;
                for (index, slot) in canonical.chunks_exact_mut(4).enumerate() {
                    if slots.get(next) == Some(&index) {
                        for (out, &v) in slot.iter_mut().zip(&row[4 * next..]) {
                            *out = v as u8;
                        }
                        coupling = slot[3];
                        next += 1;
                    } else {
                        slot.copy_from_slice(&[0, 0, 1, coupling]);
                    }
                }
                canonical[4 * peel.len()..]
                    .copy_from_slice(&[row[width - 2] as u8, row[width - 1] as u8]);
                hash.update(&canonical);
                count += 1;
                if count == parent {
                    prefix = hash.clone();
                }
            }
        }
        ensure!(
            block.get("rows_sha256").and_then(Value::as_str)
                == Some(format!("{:x}", hash.finalize()).as_str())
                && block.get("prefix_sha256").and_then(Value::as_str)
                    == Some(format!("{:x}", prefix.finalize()).as_str()),
            "LBL row digest mismatch in block {origin}"
        );
    }
    ensure!(output == reader.block_lengths().len(), "missing LBL blocks");
    Ok(())
}

pub(crate) fn reuse_maps(
    target: &mut DescriptorReader,
    source_id: &str,
    source_sizes: &[i64],
    orbital_count: usize,
) -> Result<(Vec<i32>, Vec<i32>)> {
    let child = target
        .lbl
        .clone()
        .context("missing [lbl] in target header; regenerate with csfs-split")?;
    let parent = child.get("parent").context("target has no LBL parent")?;
    let binding = parent
        .get("binding")
        .context("missing LBL parent binding")?;
    ensure!(
        binding.get("descriptor_sha256").and_then(Value::as_str) == Some(source_id),
        "LBL parent differs from saved shards"
    );
    let sibling = |key: &str| -> Result<_> {
        let name = parent
            .get(key)
            .and_then(Value::as_str)
            .context("missing LBL source name")?;
        ensure!(
            Path::new(name).file_name().and_then(|s| s.to_str()) == Some(name),
            "invalid LBL source filename"
        );
        Ok(target.header_directory.join(name))
    };
    let mut source = DescriptorReader::open(&sibling("descriptor")?, &sibling("header")?, 8192)?;
    let previous = source
        .lbl
        .clone()
        .context("missing [lbl] in parent header")?;
    let layer = previous
        .get("layer")
        .and_then(Value::as_integer)
        .context("missing LBL layer")?;
    ensure!(
        source.basis_id() == source_id.as_bytes()
            && binding.get("header_sha256").and_then(Value::as_str)
                == Some(source.header_sha256.as_str())
            && child.get("format").and_then(Value::as_str) == Some("rcsfs.lbl-header.v1")
            && previous.get("format") == child.get("format")
            && layer > 0
            && layer.checked_add(1).context("invalid LBL layer")?
                == child
                    .get("layer")
                    .and_then(Value::as_integer)
                    .context("missing child layer")?
            && previous.get("source").is_some()
            && previous.get("source") == child.get("source")
            && previous.get("source_peel") == child.get("source_peel"),
        "incompatible adjacent LBL headers"
    );
    let core = source.core_count();
    ensure!(
        source.orbitals().len() == orbital_count
            && core == target.core_count()
            && source.orbitals()[..core] == target.orbitals()[..core]
            && source.electron_count() == target.electron_count()
            && source
                .block_lengths()
                .iter()
                .copied()
                .eq(source_sizes.iter().map(|&n| n as u64)),
        "incompatible LBL source or shard dimensions"
    );
    let orbitals = embedding(source.orbitals(), target.orbitals())?;
    let peel = child
        .get("source_peel")
        .and_then(Value::as_array)
        .context("missing LBL source peel")?
        .iter()
        .map(|s| parse_orbital_label(s.as_str().context("invalid LBL orbital")?))
        .collect::<Result<Vec<_>>>()?;
    ensure!(
        peel.iter().collect::<std::collections::HashSet<_>>().len() == peel.len()
            && !peel.iter().any(|o| source.orbitals()[..core].contains(o)),
        "invalid LBL source peel"
    );
    verify_layer(&mut source, &previous, &peel)?;
    verify_layer(target, &child, &peel)?;
    let old = previous["blocks"].as_array().unwrap();
    let new = child["blocks"].as_array().unwrap();
    ensure!(old.len() == new.len(), "inconsistent LBL block tables");
    let mut blocks = vec![0; target.block_lengths().len()];
    for (parent, child) in old.iter().zip(new) {
        ensure!(
            parent["rows"] == child["parent_rows"]
                && parent["rows_sha256"] == child["prefix_sha256"],
            "LBL prefix differs from parent"
        );
        if let Some(i) = parent.get("output_block").and_then(Value::as_integer) {
            let j = child["output_block"]
                .as_integer()
                .context("missing child block")? as usize;
            ensure!(
                source.block_symmetries()[i as usize] == target.block_symmetries()[j],
                "LBL symmetry mismatch"
            );
            blocks[j] = i as i32 + 1;
        }
    }
    Ok((blocks, orbitals.iter().map(|&i| i as i32 + 1).collect()))
}
