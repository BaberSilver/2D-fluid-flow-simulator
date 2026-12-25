module stream_mod
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: cx(9) = [0,  1, 0, -1, 0, 1, -1, -1, 1]
    integer, parameter :: cy(9) = [0,  0, 1, 0, -1, 1, 1, -1, -1]    
    integer, parameter :: opp(9) = [1, 4, 5, 2, 3, 8, 9, 6, 7]
    real(dp), parameter :: w(9) = [4.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp,&
        1.0_dp/9.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp]
    integer, parameter :: nx = 64
    integer, parameter :: ny = 64
        
    contains

    subroutine streamall(f)
        real(dp), intent(inout) :: f(9,nx,ny)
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

    subroutine bounceback(f)
        real(dp), intent(inout) :: f(9)
        real(dp) :: temp(9)
        integer :: d
        temp = f
        do d = 1, 9
            f(d) = temp(opp(d))
        end do
    end subroutine bounceback

    subroutine lid(f,rho_wall,u_lid)
        real(dp), intent(inout) :: f(9)
        real(dp), intent(in) :: rho_wall, u_lid
        real(dp) :: temp(9)
        integer :: d
        temp = f
        do d = 1, 9
            f(d) = temp(opp(d)) + 6 * w(d) * rho_wall * (cx(d)*u_lid)
        end do
    end subroutine lid

end module stream_mod
program stream
    use stream_mod
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: f(9,nx,ny)
    real(dp) :: ux_row(nx), uy_row(ny), rho, ux, uy
    integer :: i,j,direction,step,total_steps,unit
    unit = 10
    total_steps = 5000
    do direction = 1, 9
        f(direction,:,:) = w(direction)
    end do
    f(:,5,5) = 1.1_dp * w
    do step = 1, total_steps
        call streamall(f)
        do i = 1, nx
            do j = 1, ny
                if(i == 1 .or. i == nx .or. j == 1 .or. j == ny) then
                    if(j == ny) then
                        call lid(f(:,i,j), 1.0_dp, 0.1_dp)
                    else
                        call bounceback(f(:,i,j))
                    end if
                else
                    call collide(f(:,i,j))
                end if
            end do
        end do
    end do
    do j = ny-1, 2, -1
        do i = 1, nx
            ux_row(i) = sum(cx*f(:,i,j)) / sum(f(:,i,j))
            uy_row(i) = sum(cy*f(:,i,j)) / sum(f(:,i,j))
        end do
        print '(*(f10.4))', ux_row(2:nx-1)
        print '(*(f10.4))', uy_row(2:nx-1)
    end do
    open(newunit=unit, file='output.txt', status='replace')
    do j = 2, ny-1
        do i = 2, nx-1
            rho = sum(f)
            ux = sum(cx*f) / rho
            uy = sum(cy*f) / rho
            write(unit,*) i, j, rho, ux, uy
        end do
        write(unit,*) ''
    end do
    close(unit)
end program stream