module wfn_merge_command
    use application_config, only: load_config, cfg_text, cfg_int, cfg_item, cfg_has
    implicit none (type, external)
    private
    public :: merge_request, read_merge_request

    type :: source_request
        character(:), allocatable :: path, mapping
    end type
    type :: merge_request
        character(:), allocatable :: mode, input, output, mapping, report_dir, header, descriptor
        type(source_request), allocatable :: sources(:)
    end type
contains
    subroutine read_merge_request(request)
        type(merge_request), intent(out) :: request
        integer :: i

        call load_config("wfn-merge")
        request%mode = cfg_text("mode")
        request%input = cfg_text("input",cfg_text("base"))
        request%report_dir = cfg_text("report_dir")
        if (cfg_has("output")) request%output = cfg_text("output")
        if (cfg_has("map")) request%mapping = cfg_text("map")
        if (cfg_has("header")) request%header = cfg_text("header")
        if (cfg_has("descriptor")) request%descriptor = cfg_text("descriptor")
        allocate(request%sources(cfg_int("sources")))
        do i=1,size(request%sources)
            request%sources(i)%path = cfg_text(cfg_item("sources",i)//".path")
            request%sources(i)%mapping = cfg_text(cfg_item("sources",i)//".map")
        end do
    end subroutine
end module wfn_merge_command
