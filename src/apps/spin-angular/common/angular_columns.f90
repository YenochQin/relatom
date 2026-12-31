module angular_columns
    use angular_column_storage, only: sparse_columns => column_storage
    implicit none (type, external)
    private
    public :: sparse_columns
end module angular_columns
