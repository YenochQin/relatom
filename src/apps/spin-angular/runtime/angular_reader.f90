module angular_reader
    use angular_dataset_files, only: angular_dataset => angular_file, angular_threshold
    implicit none (type, external)
    private
    public :: angular_dataset, angular_threshold
end module angular_reader
