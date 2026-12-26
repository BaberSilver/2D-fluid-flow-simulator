module lbm
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: cx(9) = [0,  1, 0, -1, 0, 1, -1, -1, 1]
    integer, parameter :: cy(9) = [0,  0, 1, 0, -1, 1, 1, -1, -1]    
    integer, parameter :: opp(9) = [1, 4, 5, 2, 3, 8, 9, 6, 7]
    real(dp), parameter :: w(9) = [4.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp,&
        1.0_dp/9.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp]
    real(dp), parameter :: U = 0.1_dp
    
    contains

    subroutine streamall(f)
        real(dp), intent(inout) :: f(:,:,:)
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

    subroutine collide(f,tau)
        real(dp), intent(inout) :: f(9)
        real(dp), intent(in) :: tau
        real(dp) :: rho, ux, uy, feq(9)
        rho = sum(f)
        ux = sum(cx*f) / rho
        uy = sum(cy*f) / rho
        call equilibrium(rho, ux, uy, feq)
        f = f - (f - feq) / tau

    end subroutine collide

    subroutine bounceback(f)
        real(dp), intent(inout) :: f(9)
        f = f(opp)
    end subroutine bounceback

    subroutine write_velocity(f, filename, solid)
        real(dp), intent(in) :: f(:,:,:)
        character(len=*), intent(in) :: filename
        logical, intent(in) :: solid(:,:)
        integer :: i,j,unit
        real(dp) :: rho, ux, uy
        open(newunit=unit, file=filename, status='replace')
        do j = 1, size(f,3)
            do i = 1, size(f,2)
                if(solid(i,j)) then
                    rho = sum(f(:,i,j))
                    ux = 0.0_dp
                    uy = 0.0_dp
                else
                    rho = sum(f(:,i,j))
                    ux = sum(cx*f(:,i,j)) / rho
                    uy = sum(cy*f(:,i,j)) / rho
                end if
                write(unit,*) i, j, ux, uy
            end do
            write(unit,*) ''
        end do
        close(unit)
    end subroutine write_velocity

end module lbm