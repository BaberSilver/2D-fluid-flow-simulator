module stream_mod
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: cx(9) = [0,  1, 0, -1, 0, 1, -1, -1, 1]
    integer, parameter :: cy(9) = [0,  0, 1, 0, -1, 1, 1, -1, -1]    
    real(dp), parameter :: w(9) = [4.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp,&
        1.0_dp/9.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp]
        
    contains

    subroutine streamall(f)
        real(dp), intent(inout) :: f(9,10,10)
        integer :: d
        do d = 1, 9
            f(d,:,:) = cshift(f(d,:,:), -cx(d), dim=1)
            f(d,:,:) = cshift(f(d,:,:), -cy(d), dim=2)
        end do
    end subroutine streamall

    subroutine equilibrium(rho,ux,uy,feq)
        real(dp), intent(in)  :: rho, ux, uy
        real(dp), intent(out) :: feq(9)
        real(dp) :: cu
        integer :: d
        do d = 1, 9
            cu = cx(d)*ux + cy(d)*uy
            feq(d) = w(d)*rho*(1.0_dp + 3.0_dp*cu + 4.5_dp*cu**2 - 1.5_dp*(ux**2 + uy**2))
        end do
    end subroutine equilibrium

    subroutine collide(f)
        real(dp), intent(inout) :: f(9)
        real(dp) :: rho, ux, uy, feq(9), tau
        tau = 1.0_dp
        rho = sum(f)
        ux = sum(cx*f) / rho
        uy = sum(cy*f) / rho
        call equilibrium(rho, ux, uy, feq)
        f = f - (f - feq) / tau

    end subroutine collide

    subroutine print_matrix(g)
        real(dp), intent(in) :: g(10,10)
        integer :: row
        do row = 1, 10
            print '(10F5.1)', g(row,:)
        end do
        print *, 'sum =', sum(g)
    end subroutine print_matrix

end module stream_mod
program stream
    use stream_mod
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: f(9,10,10)
    integer :: i,j,d
    do d = 1, 9
        f(d,:,:) = w(d)
    end do
    f(:,5,5) = 1.1_dp * w
    print *, "sum of f:", sum(f)
    do d = 1, 3
        call streamall(f)
        do i = 1, 10
            do j = 1, 10
                call collide(f(:,i,j))
            end do
        end do
        print '(10F7.3)', sum(f, dim=1)
        print *,""
    end do
    print *, "sum of f:", sum(f)
    print '(10F7.3)', sum(f, dim=1)
end program stream