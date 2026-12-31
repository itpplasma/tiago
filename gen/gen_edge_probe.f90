program gen_edge_probe
    !! Mean signals of a Langmuir and a Mach probe and their derivatives in the
    !! plasma at the probe. The ions reach the sheath with the sound speed
    !! c_s = sqrt(e (T_e + T_i)/m_i), the electrons are Maxwellian.
    use fortsym_string, only: str, chars
    use fortsym_expr, only: expr_t, sym, num, log, sqrt, operator(+), &
        operator(-), operator(*), operator(/), operator(**)
    use fortsym_diff, only: diff
    use fortsym_kernel, only: kernel_spec_t, emit_kernel
    implicit none
    type(expr_t) :: x(5), e, mi, me, share, pi, cs, value(3), roots(18)
    type(kernel_spec_t) :: spec
    character(:), allocatable :: code
    character(8), parameter :: names(3) = [character(8) :: 'current', 'mach', 'floating']
    character(3), parameter :: inputs(5) = [character(3) :: 'ne', 'te', 'ti', 'u', 'phi']
    integer :: i, j, unit

    do i = 1, 5
        x(i) = sym(trim(inputs(i)))
    end do
    e = sym('charge'); mi = sym('ion_mass'); me = sym('electron_mass')
    share = sym('share'); pi = sym('pi')
    cs = sqrt(e*(x(2) + x(3))/mi)
    ! The density at the sheath is the given share of that in the plasma sampled.
    value(1) = share*e*x(1)*cs
    value(2) = x(4)/cs
    ! No current: c_s = (1/4) sqrt(8 e T_e/(pi m_e)) exp(-(phi - V_f)/T_e).
    value(3) = x(5) - x(2)*log(mi*x(2)/(num(2)*pi*me*(x(2) + x(3))))/num(2)
    allocate (spec%outputs(18))
    do i = 1, 3
        roots(6*i - 5) = value(i)
        spec%outputs(6*i - 5) = str(trim(names(i)))
        do j = 1, 5
            roots(6*i - 5 + j) = diff(value(i), x(j))
            spec%outputs(6*i - 5 + j) = str(trim(names(i))//'_'//trim(inputs(j)))
        end do
    end do
    spec%name = str('edge_probe_signal')
    spec%module_name = str('tiago_edge_probe_signal')
    spec%args = [str('ne'), str('te'), str('ti'), str('u'), str('phi'), str('share'), &
        str('charge'), str('ion_mass'), str('electron_mass'), str('pi')]
    spec%generator = str('gen/gen_edge_probe.f90')
    spec%generator_revision = str('fortsym cd4f7bb47e69a794da926ac9f03930efa9e49581')
    spec%regenerate_command = str('build-codegen/gen_edge_probe')
    spec%pure_procedure = .true.
    code = chars(emit_kernel(roots, spec))
    open (newunit=unit, file='src/generated/edge_probe_signal.f90', status='replace')
    write (unit, '(A)') code(:len(code) - 1)
    close (unit)
end program
