module cylinder_mod
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: cx(9) = [0,  1, 0, -1, 0, 1, -1, -1, 1]
    integer, parameter :: cy(9) = [0,  0, 1, 0, -1, 1, 1, -1, -1]    
    integer, parameter :: opp(9) = [1, 4, 5, 2, 3, 8, 9, 6, 7]
    real(dp), parameter :: w(9) = [4.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp,&
        1.0_dp/9.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp]
    integer, parameter :: nx = 400
    integer, parameter :: ny = 200
    real(dp), parameter :: tau = 0.56_dp
    real(dp), parameter :: D = 20.0_dp
    real(dp), parameter :: U = 0.1_dp
    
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

end module cylinder_mod
program cylinder
    use cylinder_mod
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer :: i,j ,step,total_steps,step_gap,step_prev,unit,n_gaps
    real(dp) :: f(9,nx,ny)
    real(dp) :: feq(9),temp(9)
    real(dp) :: St,T
    real(dp) :: rho, ux, uy, uy_prev1,uy_prev2, u_out, v_out
    logical :: solid(nx,ny)
    character(len=50) :: filename
    total_steps = 20000
    ux = 0.1_dp
    uy = 0.0_dp
    rho = 1.0_dp
    T = 0.0_dp
    n_gaps = 0
    step_gap = 0
    step_prev = 0
    uy_prev1 = 0.0_dp
    uy_prev2 = 0.0_dp
    do i = 1, nx
        do j = 1, ny
            solid(i,j) = (i-104)**2 + (j-100)**2 <= 10**2
        end do
    end do
    call equilibrium(rho, ux, 0.02_dp, temp)
    call equilibrium(rho, ux, uy, feq)
    do i = 1, nx
        do j = 1, ny
            if (i >= 120 .and. i <= 140 .and. j >= 90 .and. j <= 110)  then
                f(:,i,j) = temp
            else
                f(:,i,j) = feq
            end if
        end do
    end do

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
        if(step>=10000 .and. mod(step,100) == 0) then
            uy_prev2 = uy_prev1
            uy_prev1 = uy
            uy = sum(cy * f(:,164,100)) / sum(f(:,164,100))
            if(uy_prev1>uy_prev2 .and. uy_prev1>uy) then
                print *, "Flow has reached peak."
                print *, "Step: ", step - 100
                print *, "Velocity at (164,100): ", uy_prev1
                if(n_gaps /= 0) then
                    step_gap = abs(step - step_prev)
                end if
                step_prev = step
                T = T + step_gap
                n_gaps = n_gaps + 1
            end if
        end if
        if(step>10000 .and. mod(step,100) == 0) then
            write(filename, '(A,I5.5,A)') 'frames/velocity_', step, '.dat'
            open(newunit=unit, file=filename, status='replace')
            do j = 1, ny
                do i = 1, nx
                    rho = sum(f(:,i,j))
                    if(solid(i,j)) then
                        u_out = 0.0_dp
                        v_out = 0.0_dp
                    else
                        u_out = sum(cx*f(:,i,j)) / rho
                        v_out = sum(cy*f(:,i,j)) / rho
                    end if
                    write(unit,*) i, j, u_out, v_out
                end do
                write(unit,*) ''
            end do
            close(unit)
        end if
    end do
    n_gaps = n_gaps - 1
    if (n_gaps > 0) then
        T = T / n_gaps
        St = D / (U * T)
    end if
    print *, "Average period: ", T
    print *, "Strouhal number: ", St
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
end program cylinder