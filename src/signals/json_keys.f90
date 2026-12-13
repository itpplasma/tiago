module tiago_json_keys
    !! Duplicate-key check for parsed JSON. json-fortran's own check walks the
    !! tree through an internal-procedure callback, which Flang passes through
    !! a stack trampoline that macOS on arm64 cannot execute.
    use json_module, only: json_file, json_core, json_value, json_object, json_array
    implicit none
    private
    public :: has_duplicate_keys

    type :: name_t
        character(:), allocatable :: text
    end type name_t

contains

    !> True when any object in the document has two members with one name.
    logical function has_duplicate_keys(file) result(duplicate)
        type(json_file), intent(inout) :: file
        type(json_core) :: core
        type(json_value), pointer :: root

        duplicate = .false.
        call file%get(root)
        if (.not. associated(root)) return
        call file%get_core(core)
        duplicate = subtree_has_duplicates(core, root)
    end function has_duplicate_keys

    recursive logical function subtree_has_duplicates(core, node) result(duplicate)
        type(json_core), intent(inout) :: core
        type(json_value), pointer, intent(in) :: node
        type(json_value), pointer :: child
        type(name_t), allocatable :: names(:)
        integer :: n, var_type, i

        duplicate = .false.
        call core%info(node, var_type=var_type, n_children=n)
        if (var_type /= json_object .and. var_type /= json_array) return
        if (var_type == json_object) allocate (names(n))
        call core%get_child(node, child)
        do i = 1, n
            if (var_type == json_object) call core%info(child, name=names(i)%text)
            if (subtree_has_duplicates(core, child)) then
                duplicate = .true.
                return
            end if
            call core%get_next(child, child)
        end do
        if (var_type == json_object) duplicate = repeated(names)
    end function subtree_has_duplicates

    !> Sort the names (shell sort, O(n log^2 n)) and compare neighbours.
    logical function repeated(names)
        type(name_t), intent(inout) :: names(:)
        type(name_t) :: held
        integer :: gap, i, j

        gap = size(names)/2
        do while (gap > 0)
            do i = gap + 1, size(names)
                call move_alloc(names(i)%text, held%text)
                j = i
                do while (j > gap)
                    if (llt(names(j - gap)%text, held%text) .or. &
                        names(j - gap)%text == held%text) exit
                    call move_alloc(names(j - gap)%text, names(j)%text)
                    j = j - gap
                end do
                call move_alloc(held%text, names(j)%text)
            end do
            gap = gap/2
        end do
        repeated = .false.
        do i = 2, size(names)
            if (names(i)%text == names(i - 1)%text .and. &
                len(names(i)%text) == len(names(i - 1)%text)) then
                repeated = .true.
                return
            end if
        end do
    end function repeated

end module tiago_json_keys
