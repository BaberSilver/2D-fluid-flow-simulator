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
    real(dp), parameter :: tau = 0.686_dp
        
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
        real(dp) :: rho, ux, uy, feq(9)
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
    real(dp) :: rho, ux, uy, rho_wall, u_lid
    integer :: i,j,direction,step,total_steps,unit
    total_steps = 10000
    rho_wall = 1.0_dp
    u_lid = 0.1_dp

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
                        call lid(f(:,i,j), rho_wall, u_lid)
                    else
                        call bounceback(f(:,i,j))
                    end if
                else
                    call collide(f(:,i,j))
                end if
            end do
        end do
    end do

    open(newunit=unit, file='velocity.dat', status='replace')
    do j = 2, ny-1
        do i = 2, nx-1
            rho = sum(f(:,i,j))
            ux = sum(cx*f(:,i,j)) / rho
            uy = sum(cy*f(:,i,j)) / rho
            write(unit,*) i, j, ux, uy
        end do
        write(unit,*) ''
    end do
    close(unit)
end program stream