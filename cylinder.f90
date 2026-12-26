program cylinder
    use lbm
    use , intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: nx = 400, ny = 200
    integer :: i,j ,step,total_steps,step_gap,step_prev,n_gaps
    real(dp) :: f(9,nx,ny)
    real(dp) :: feq(9),temp(9)
    real(dp) :: St,T,tau,D
    real(dp) :: rho, ux, uy, uy_prev1,uy_prev2
    logical :: solid(nx,ny)
    character(len=50) :: filename
    D = 20.0_dp
    tau = 0.56_dp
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
                    call collide(f(:,i,j),tau)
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
            call write_velocity(f, filename,solid)
        end if
    end do
    n_gaps = n_gaps - 1
    if (n_gaps > 0) then
        T = T / n_gaps
        St = D / (U * T)
    end if
    print *, "Average period: ", T
    print *, "Strouhal number: ", St
    call write_velocity(f, 'velocity.dat',solid)
    
end program cylinder