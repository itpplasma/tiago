module tiago_edge_provider
    !! Plasma of an edge code at the places of measurement, for given transport
    !! parameters, over files and one command. See docs/edge-probes.md.
    !!
    !! TIAGO writes run_dir/points.csv once and run_dir/NNNN/parameters.csv per
    !! plasma, and calls `command run_dir/NNNN ...`. The command returns when
    !! each directory holds sample.csv or cannot get one. A plasma that is
    !! already there for the same parameters is not calculated again, so an
    !! interrupted fit continues.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private

    integer, parameter, public :: E_NE = 1, E_TE = 2, E_TI = 3, E_FLOW = 4, E_PHI = 5
    integer, parameter, public :: EDGE_QUANTITIES = 5
    integer, parameter, public :: EDGE_NAME = 32
    character(len=*), parameter :: columns = 'ne_m3,te_ev,ti_ev,flow_m_s,potential_v'

    type, public :: edge_sample_t
        !> Quantities at the points, their slopes in (R, Z) [1/m] and their
        !> derivatives in the logarithm of the parameters.
        real(dp), allocatable :: q(:, :), dx(:, :, :), dp(:, :, :)
        logical :: response = .false.          !! dp was given
    end type

    type, public :: edge_provider_t
        character(len=:), allocatable :: command, run_dir
        character(len=EDGE_NAME), allocatable :: names(:)
        integer :: n_points = 0, made = 0, calls = 0
        real(dp), allocatable, private :: known(:, :)
        type(edge_sample_t), allocatable, private :: samples(:)
        logical, allocatable, private :: good(:)
    contains
        procedure :: start
        procedure :: plasma
    end type

    public :: write_edge_sample

contains

    subroutine start(self, command, run_dir, names, x, surface)
        class(edge_provider_t), intent(inout) :: self
        character(len=*), intent(in) :: command, run_dir, names(:), surface(:)
        real(dp), intent(in) :: x(:, :)        !! (R [m], phi [rad], Z [m]; point)
        integer :: unit, i, status
        self%command = trim(command); self%run_dir = trim(run_dir)
        self%names = names
        self%n_points = size(x, 2); self%made = 0; self%calls = 0
        if (allocated(self%known)) deallocate (self%known, self%samples, self%good)
        allocate (self%known(size(names), 0), self%samples(0), self%good(0))
        call execute_command_line("mkdir -p '"//self%run_dir//"'", exitstat=status)
        if (status /= 0) error stop 'edge provider: run_dir'
        open (newunit=unit, file=self%run_dir//'/points.csv', status='replace', action='write')
        write (unit, '(a)') 'r_m,phi_rad,z_m,surface'
        do i = 1, self%n_points
            write (unit, '(3(es23.16,","),a)') x(:, i), trim(surface(i))
        end do
        close (unit)
    end subroutine start

    !> Plasmas for the parameters of every column. Unknown ones are calculated in one call.
    subroutine plasma(self, parameters, samples, ok)
        class(edge_provider_t), intent(inout) :: self
        real(dp), intent(in) :: parameters(:, :)
        type(edge_sample_t), allocatable, intent(out) :: samples(:)
        logical, allocatable, intent(out) :: ok(:)
        character(len=:), allocatable :: line, dir
        integer :: at(size(parameters, 2)), k, first, status, need
        logical :: there
        first = self%made + 1
        line = self%command
        need = 0
        do k = 1, size(parameters, 2)
            at(k) = findloc([(all(same(self%known(:, status), parameters(:, k))), &
                status=1, self%made)], .true., 1)
            if (at(k) > 0) cycle
            self%known = reshape([self%known, parameters(:, k)], &
                [size(parameters, 1), self%made + 1])
            self%made = self%made + 1
            at(k) = self%made
            dir = directory(self, at(k))
            if (unchanged(dir, parameters(:, k))) then
                inquire (file=dir//'/sample.csv', exist=there)
                if (there) cycle
            else
                call write_parameters(dir, self%names, parameters(:, k))
            end if
            line = line//" '"//dir//"'"
            need = need + 1
        end do
        if (need > 0) then
            self%calls = self%calls + 1
            call execute_command_line(line, exitstat=status)
        end if
        do k = first, self%made
            self%samples = [self%samples, edge_sample_t()]
            self%good = [self%good, .false.]
            call read_sample(directory(self, k)//'/sample.csv', self%names, self%n_points, &
                self%samples(k), self%good(k))
        end do
        samples = self%samples(at)
        ok = self%good(at)
    end subroutine plasma

    elemental logical function same(a, b)
        real(dp), intent(in) :: a, b
        same = abs(a - b) <= 1e-12_dp*max(abs(a), abs(b))
    end function same

    function directory(self, k) result(dir)
        class(edge_provider_t), intent(in) :: self
        integer, intent(in) :: k
        character(len=:), allocatable :: dir
        character(len=8) :: text
        write (text, '(i4.4)') k
        dir = self%run_dir//'/'//trim(text)
    end function directory

    logical function unchanged(dir, parameters)
        character(len=*), intent(in) :: dir
        real(dp), intent(in) :: parameters(:)
        character(len=EDGE_NAME) :: name
        real(dp) :: value
        integer :: unit, io, i
        unchanged = .false.
        open (newunit=unit, file=dir//'/parameters.csv', status='old', action='read', iostat=io)
        if (io /= 0) return
        read (unit, *, iostat=io)
        do i = 1, size(parameters)
            read (unit, *, iostat=io) name, value
            if (io /= 0) exit
            if (.not. same(value, parameters(i))) exit
        end do
        unchanged = i > size(parameters)
        close (unit)
    end function unchanged

    subroutine write_parameters(dir, names, parameters)
        character(len=*), intent(in) :: dir, names(:)
        real(dp), intent(in) :: parameters(:)
        integer :: unit, i, status
        call execute_command_line("mkdir -p '"//dir//"' && rm -f '"//dir//"/sample.csv'", &
            exitstat=status)
        if (status /= 0) error stop 'edge provider: directory of a plasma'
        open (newunit=unit, file=dir//'/parameters.csv', status='replace', action='write')
        write (unit, '(a)') 'parameter,value'
        do i = 1, size(names)
            write (unit, '(a,",",es23.16)') trim(names(i)), parameters(i)
        end do
        close (unit)
    end subroutine write_parameters

    !> Rows are `point,derivative` and the quantities. derivative is value, r, z or ln_ and
    !> the name of a parameter. Derivatives in other parameters are skipped.
    subroutine read_sample(file, names, n, sample, ok)
        character(len=*), intent(in) :: file, names(:)
        integer, intent(in) :: n
        type(edge_sample_t), intent(out) :: sample
        logical, intent(out) :: ok
        character(len=256) :: line
        character(len=EDGE_NAME + 3) :: kind
        real(dp) :: v(EDGE_QUANTITIES), nan
        logical, allocatable :: got(:, :)
        integer :: unit, io, point, p
        ok = .false.
        nan = ieee_value(nan, ieee_quiet_nan)
        allocate (sample%q(EDGE_QUANTITIES, n), sample%dx(2, EDGE_QUANTITIES, n), &
            sample%dp(size(names), EDGE_QUANTITIES, n), source=0.0_dp)
        allocate (got(-2:size(names), n), source=.false.)
        open (newunit=unit, file=file, status='old', action='read', iostat=io)
        if (io /= 0) return
        read (unit, '(a)', iostat=io) line
        if (io /= 0 .or. line /= 'point,derivative,'//columns) then
            close (unit)
            return
        end if
        do
            v = nan
            read (unit, *, iostat=io) point, kind, v
            if (io /= 0) exit
            if (point < 1 .or. point > n) exit
            select case (kind)
            case ('value')
                sample%q(:, point) = v; p = 0
            case ('r')
                sample%dx(1, :, point) = v; p = -1
            case ('z')
                sample%dx(2, :, point) = v; p = -2
            case default
                p = findloc('ln_'//names == kind, .true., 1)
                if (p == 0) cycle
                sample%dp(p, :, point) = v
            end select
            got(p, point) = .true.
        end do
        close (unit)
        ! A row that cannot be read or a file cut off is no plasma.
        ok = is_iostat_end(io) .and. all(got(-2:0, :))
        if (ok) ok = all(ieee_is_finite(sample%q(:E_TI, :))) .and. all(sample%q(:E_TI, :) > 0)
        sample%response = ok .and. all(got(1:, :))
    end subroutine read_sample

    !> The file that a provider in Fortran writes.
    subroutine write_edge_sample(file, names, sample)
        character(len=*), intent(in) :: file, names(:)
        type(edge_sample_t), intent(in) :: sample
        integer :: unit, i, p
        open (newunit=unit, file=file, status='replace', action='write')
        write (unit, '(a)') 'point,derivative,'//columns
        do i = 1, size(sample%q, 2)
            call row('value', sample%q(:, i))
            call row('r', sample%dx(1, :, i))
            call row('z', sample%dx(2, :, i))
            if (.not. sample%response) cycle
            do p = 1, size(names)
                call row('ln_'//trim(names(p)), sample%dp(p, :, i))
            end do
        end do
        close (unit)
    contains
        subroutine row(kind, v)
            character(len=*), intent(in) :: kind
            real(dp), intent(in) :: v(:)
            write (unit, '(i0,",",a,*(:,",",es23.16))') i, kind, v
        end subroutine row
    end subroutine write_edge_sample
end module tiago_edge_provider
