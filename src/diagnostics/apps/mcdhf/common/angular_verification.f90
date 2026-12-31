! Optional rank-local numerical witnesses. Reporting never performs a reduction.
module angular_verification
    use iso_fortran_env, only: int64, real64
    use angular_contractions, only: mcp_epoch => density_epoch
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: open_verification, close_verification, log_bits, log_matrix, log_radial_grid, verification_enabled
    logical, protected :: verification_enabled = .false.
    integer :: bits_unit = -1
contains
    subroutine open_verification(path,creation)
        character(*), intent(in) :: path,creation
        integer :: status
        character(512) :: message
        open(newunit=bits_unit,file=path,status=creation,action="write",iostat=status,iomsg=message)
        if (status /= 0) call fail_file_io("Open "//path,status,message)
        verification_enabled = .true.
    end subroutine

    subroutine close_verification()
        integer :: status
        character(512) :: message
        if (.not. verification_enabled) return
        close(bits_unit,iostat=status,iomsg=message)
        if (status /= 0) call fail_file_io("Close angular verification",status,message)
        verification_enabled = .false.
        bits_unit = -1
    end subroutine

    subroutine log_bits(phase, orbital, block, channel, label, value)
        character(*), intent(in) :: phase
        integer, intent(in) :: orbital, block, channel
        integer(int64), intent(in) :: label
        real(real64), intent(in) :: value
        if (verification_enabled) write(bits_unit,'(A,5(1X,I0),1X,Z16.16)') phase,mcp_epoch,orbital,block,channel,label, &
            transfer(value,0_int64)
    end subroutine log_bits

    subroutine log_matrix(phase,block,values)
        character(*), intent(in) :: phase
        integer, intent(in) :: block
        real(real64), intent(in) :: values(:)
        integer(int64) :: entry
        if (.not. verification_enabled) return
        do entry = 1,size(values,kind=int64)
            call log_bits(phase,0,block,0,entry,values(entry))
        end do
    end subroutine

    subroutine log_radial_grid(phase, orbital, grid_point_count)
        use radial_potential, only: orbital_y_potential
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        character(*), intent(in) :: phase
        integer, intent(in) :: orbital, grid_point_count
        integer :: radial_grid_index
        if (.not. verification_enabled) return
        do radial_grid_index = 1, grid_point_count
            call log_bits(phase,orbital,0,1,int(radial_grid_index,int64),orbital_y_potential(radial_grid_index))
            call log_bits(phase,orbital,0,2,int(radial_grid_index,int64),large_exchange_source(radial_grid_index))
            call log_bits(phase,orbital,0,3,int(radial_grid_index,int64),small_exchange_source(radial_grid_index))
        end do
    end subroutine log_radial_grid

end module angular_verification
