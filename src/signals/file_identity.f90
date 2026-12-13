module tiago_file_identity
    !! File identity by device and inode. INQUIRE(FILE=..., OPENED=...) is not
    !! portable for this: gfortran matches links, Flang compares names.
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
    implicit none
    private
    public :: same_file

    interface
        function c_same_file(path, other) result(same) bind(c, name='tiago_same_file')
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: path(*), other(*)
            integer(c_int) :: same
        end function c_same_file
    end interface

contains

    !> 1 when both paths name the same file, 0 when they differ or `other` does
    !> not exist, -1 when `path` cannot be inspected.
    integer function same_file(path, other)
        character(len=*), intent(in) :: path, other

        same_file = int(c_same_file(trim(path)//c_null_char, trim(other)//c_null_char))
    end function same_file

end module tiago_file_identity
