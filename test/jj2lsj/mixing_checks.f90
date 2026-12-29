! Independent rectangular reference for small, deliberately uneven mixing fixtures.
module mixing_checks
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use jj2lsj_basis_blocks, only: mixing_block, build_mixing_layout
    use mixing_file_format, only: mixing_file, open_mixing_input, next_mixing_block, &
        read_mixing_levels, assemble_mixing_block
    implicit none (type, external)
    private
    public :: check_mixing, check_large_layout
contains
    subroutine check_large_layout()
        type(mixing_file) :: file
        type(mixing_block) :: blocks(3)

        ! No payload allocation. The second block starts beyond a signed 32-bit index.
        file%block_count = 3
        file%csf_count = 150001
        file%level_count = 50003
        file%coefficient_count = 2500200001_int64
        allocate(file%block_directory(6,3))
        file%block_directory(3:5,1) = [50000,50000,0]
        file%block_directory(3:5,2) = [100000,2,50000]
        file%block_directory(3:5,3) = [1,1,50002]
        call build_mixing_layout(file,blocks)
        if (blocks(2)%offset /= 2500000000_int64 .or. blocks(3)%offset /= 2500200000_int64 .or. &
            blocks(3)%end_offset /= file%coefficient_count) error stop "Narrowed mixing prefix"
    end subroutine check_large_layout

    subroutine check_mixing()
        use read_mixing_blocks_interface, only: mixing_blocks
        use eigenstate_expansions, only: shifted_eigenvalues, hamiltonian_energy_shift
        use selected_level_indices, only: active_level_indices
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        type(mixing_file) :: file
        integer :: b, block, n, k, parity, j_code, p, q, i, s, contributing
        integer, allocatable :: roots(:), codes(:), signs(:)
        integer(int64) :: stride, offset, old_index
        real(real64), allocatable :: rectangular(:), energies(:)
        real(real64) :: shift, origin

        call open_mixing_input(file,"test.mix")
        stride = file%csf_count
        allocate(rectangular(stride*file%level_count), energies(file%level_count), &
            roots(file%level_count), codes(file%level_count), signs(file%level_count))
        p = 0
        q = 0
        offset = 0
        contributing = 0
        origin = 0.0_real64
        do b = 1,file%block_count
            call next_mixing_block(file,block,n,k,j_code,parity)
            call read_mixing_levels(file,roots(q+1:q+k),shift,energies(q+1:q+k))
            call assemble_mixing_block(file,energies(q+1:q+k),codes(q+1:q+k),signs(q+1:q+k), &
                rectangular(stride*q+p+1:),file%csf_count,j_code,parity,shift,origin,contributing)
            associate (part => mixing_blocks(b))
                if (part%offset /= offset .or. any(lbound(part%values) /= [p+1,q+1]) .or. &
                    any(ubound(part%values) /= [p+n,q+k])) error stop "Incorrect mixing block boundary"
                do s = q+1,q+k
                    do i = p+1,p+n
                        old_index = (s-1)*stride+i
                        if (transfer(part%values(i,s),0_int64) /= transfer(rectangular(old_index),0_int64)) &
                            error stop "Changed mixing coefficient bits"
                    end do
                end do
                offset = offset+size(part%values,kind=int64)
                if (part%end_offset /= offset) error stop "Gap in compact mixing storage"
            end associate
            p = p+n
            q = q+k
        end do
        close(file%unit)
        if (offset /= file%coefficient_count) error stop "Unexpected mixing payload length"
        origin = origin/contributing
        energies = energies-origin
        if (any(roots /= active_level_indices) .or. any(signs /= level_parity_signs) .or. &
            any(codes /= level_two_j_plus_one)) error stop "Changed level identity"
        if (transfer(origin,0_int64) /= transfer(hamiltonian_energy_shift,0_int64) .or. &
            any(transfer(energies,[0_int64]) /= transfer(shifted_eigenvalues,[0_int64]))) error stop "Changed energy bits"
    end subroutine check_mixing
end module mixing_checks
