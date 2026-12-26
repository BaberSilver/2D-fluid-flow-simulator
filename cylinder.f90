module stream_mod
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: cx(9) = [0,  1, 0, -1, 0, 1, -1, -1, 1]
    integer, parameter :: cy(9) = [0,  0, 1, 0, -1, 1, 1, -1, -1]    
    integer, parameter :: opp(9) = [1, 4, 5, 2, 3, 8, 9, 6, 7]
    real(dp), parameter :: w(9) = [4.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp,&
        1.0_dp/9.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp]
    integer, parameter :: nx = 400
    integer, parameter :: ny = 100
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

end module stream_mod
program stream
    use stream_mod
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: f(9,nx,ny)
    real(dp) :: feq(9)
    real(dp) :: rho, ux, uy
    integer :: i,j,step,total_steps,unit
    logical :: solid(nx,ny)
    total_steps = 5000
    ux = 0.1_dp
    uy = 0.0_dp
    do i = 1, nx
        do j = 1, ny
            solid(i,j) = (i-100)**2 + (j-50)**2 <= 10**2
        end do
    end do

    call equilibrium(1.0_dp, ux, uy, feq)
    do i = 1, nx
        do j = 1, ny
            f(:,i,j) = feq
        end do
    end do

    print *,sum(f)
    print *,""
    do step = 1, total_steps
        call streamall(f)
        !$omp parallel do private(i,j)
        do j = 1, ny
            do i = 1, nx
                if(solid(i,j)) then
                    call bounceback(f(:,i,j))
                else
                    call collide(f(:,i,j))
                end if
            end do
            f(:,1,j) = feq
            f(:,nx,j) = f(:,nx-1,j)
        end do
    end do
    print *,sum(f)
    open(newunit=unit, file='velocity.dat', status='replace')
    do j = 1, ny
        do i = 1, nx
            rho = sum(f(:,i,j))
            if(solid(i,j)) then
                ux = 0.0_dp
                uy = 0.0_dp
            else
                ux = sum(cx*f(:,i,j)) / rho
                uy = sum(cy*f(:,i,j)) / rho
            end if
            write(unit,*) i, j, ux, uy
        end do
        write(unit,*) ''
    end do
    close(unit)
end program stream