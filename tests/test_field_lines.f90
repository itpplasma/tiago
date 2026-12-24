program test_field_lines
    !! Field of coils along field lines: the oracle of the island measurement itself
    !! is in libneo (test/poincare/test_island_measure.f90).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use tiago_field_lines, only: cartesian_line_field_t
    use tiago_coil_kernels, only: build_coil_set
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer :: failures = 0

    call wire_check()
    if (failures > 0) error stop 1
    print '(a)', 'PASS'
contains
    subroutine check(name, ok)
        character(len=*), intent(in) :: name
        logical, intent(in) :: ok
        if (ok) return
        failures = failures + 1
        print '(2a)', 'FAIL: ', name
    end subroutine check

    subroutine wire_check()
        !! A straight segment on the z axis from -L to L carrying I gives the
        !! purely toroidal B_phi = mu0 I L/(2 pi R sqrt(L^2 + R^2)) at Z = 0.
        type(cartesian_line_field_t) :: wire
        real(dp), parameter :: length = 50.0_dp, current = 1.0e5_dp
        real(dp) :: b(3), expected
        integer :: status
        wire%coils = build_coil_set([0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], &
                                    [-length, length], [current, 0.0_dp])
        wire%has_coils = .true.
        call wire%sample([0.5_dp, 0.7_dp, 0.0_dp], b, status)
        expected = 4*pi*1.0e-7_dp*current*length/(2*pi*0.5_dp*sqrt(length**2 + 0.25_dp))
        call check('wire sample status', status == 0)
        call check('wire B_phi', abs(b(2) - expected) < 1.0e-12_dp*expected)
        call check('wire B_R and B_Z vanish', abs(b(1)) + abs(b(3)) < 1.0e-12_dp*expected)
        call wire%sample([-0.1_dp, 0.0_dp, 0.0_dp], b, status)
        call check('negative R rejected', status /= 0)
    end subroutine wire_check
end program test_field_lines
