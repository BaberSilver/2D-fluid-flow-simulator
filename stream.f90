program stream
    use lbm
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: nx = 64, ny = 64
    real(dp) :: f(9,nx,ny)
    real(dp) :: rho, ux, uy, rho_wall, u_lid,tau
    integer :: i,j,direction,step,total_steps,unit
    total_steps = 10000
    rho_wall = 1.0_dp
    u_lid = 0.1_dp
    tau=0.686_dp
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
                    call collide(f(:,i,j), tau)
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
    contains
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
end program stream