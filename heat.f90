program heatmap
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: u(11), u_new(11)
    real(dp) :: exact(11) = [100.0_dp, 90.0_dp, 80.0_dp, 70.0_dp, 60.0_dp, 50.0_dp, 40.0_dp, 30.0_dp, 20.0_dp, 10.0_dp, 0.0_dp]
    integer :: i, nsteps
    real(dp) :: r
    u = 0.0_dp
    u_new = 0.0_dp
    u(1) = 100.0_dp
    nsteps = 1000
    r = 0.25_dp

    print *, "Initial temperature distribution:"
    print '(11F7.3)', u
    

    do i=1,nsteps
        u_new(2:10) = u(2:10) + r * (u(1:9) - 2*u(2:10) + u(3:11))
        u(2:10) = u_new(2:10)
    end do

    u(2:10) = u_new(2:10)

    if (maxval(abs(u - exact)) < 1.0e-6_dp) print *, "PASS"

    print *, "Final temperature distribution after"
    print '(11F8.3)', u



end program heatmap