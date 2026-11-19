module multigrid_mod
    use real_type_mod, only: dp
    use read_parameters_mod, only: Ngz
    implicit none 


    !!################################ MULTIGRID MOD ###############################################
    !!                       
    !! This module contains the necessary routines (restriction, interpolation etc.)
    !! to solve elliptic PDEs using multigrid methods.
    !!
    !! We always assume that a coarse parent grid has *half* as many grid points as the fine
    !! child grid.
    !! 
    !! 
    !!#########################################################################################

    contains


    !---------------------------------------------------
    ! Interpolation Operator
    !---------------------------------------------------

    subroutine interpolate_grid(Nx,Ny,u_coarse,u_fine)
        implicit none
        integer, intent(in) :: Nx, Ny ! The grid dimensions of the *coarse* parent grid
        real(dp), intent(in) :: u_coarse(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp), intent(out) :: u_fine(1-Ngz:2*Nx+Ngz,1-Ngz:2*Ny+Ngz)
        integer :: i, j, child_i, child_j
        real(dp) :: u_slope_x, u_slope_y
        real(dp), parameter :: a=0.5625_dp, b=0.1875_dp, c=0.0625_dp ! Coefficients for Lagrange interpolation


        ! Bilinear Interpolation
        ! do j = 1, Ny
        !     child_j = 2*(j-1) + 1
        !     do i = 1, Nx
        !         child_i = 2*(i-1) + 1

        !         ! Since our new cell centres are ∆x/4 away from the previous 
        !         ! centre we must have 0.25 in front of slope terms
        !         u_slope_x =  0.5_dp*(u_coarse(i+1,j) -  u_coarse(i-1,j))
        !         u_slope_y =  0.5_dp*(u_coarse(i,j+1) -  u_coarse(i,j-1))

        !         u_fine(child_i,child_j) = u_coarse(i,j) - 0.25_dp*u_slope_x - 0.25_dp*u_slope_y

        !         u_fine(child_i+1,child_j) = u_coarse(i,j) + 0.25_dp*u_slope_x - 0.25_dp*u_slope_y

        !         u_fine(child_i,child_j+1) = u_coarse(i,j) - 0.25_dp*u_slope_x + 0.25_dp*u_slope_y

        !         u_fine(child_i+1,child_j+1) = u_coarse(i,j) + 0.25_dp*u_slope_x + 0.25_dp*u_slope_y


        !     end do
        ! end do

        ! Bilinear Lagrange Interpolation
        do j = 1, Ny
            child_j = 2*(j-1) + 1
            do i = 1, Nx
                child_i = 2*(i-1) + 1


                u_fine(child_i,child_j) = a*u_coarse(i,j) + b*(u_coarse(i-1,j) + u_coarse(i,j-1)) +c*u_coarse(i-1,j-1)

                u_fine(child_i+1,child_j) = a*u_coarse(i,j) + b*(u_coarse(i+1,j) + u_coarse(i,j-1)) +c*u_coarse(i+1,j-1)

                u_fine(child_i,child_j+1) = a*u_coarse(i,j) + b*(u_coarse(i-1,j) + u_coarse(i,j+1)) +c*u_coarse(i-1,j+1)

                u_fine(child_i+1,child_j+1) =a*u_coarse(i,j) + b*(u_coarse(i+1,j) + u_coarse(i,j+1)) +c*u_coarse(i+1,j+1)


            end do
        end do

    end subroutine interpolate_grid


    !---------------------------------------------------
    ! Restriction Operator
    !---------------------------------------------------

    subroutine restrict_grid(Nx,Ny,u_fine,u_coarse)
        implicit none
        integer, intent(in) :: Nx, Ny ! The grid dimensions of the *coarse* parent grid
        real(dp), intent(in) :: u_fine(1-Ngz:2*Nx+Ngz,1-Ngz:2*Ny+Ngz)
        real(dp), intent(out) :: u_coarse(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        integer :: i, j, child_i, child_j


        do j = 1, Ny
            child_j = 2*(j-1) + 1
            do i = 1, Nx
                child_i = 2*(i-1) + 1

                u_coarse(i,j) = 0.25_dp*(u_fine(child_i,child_j) + u_fine(child_i+1,child_j) &
                                + u_fine(child_i,child_j+1) + u_fine(child_i+1,child_j+1)) ! This is restriction operator is "exact" for cell averages and 2nd order accurate for point-values

            end do
        end do

    end subroutine restrict_grid

    !---------------------------------------------------
    ! Smoothing Operator
    !---------------------------------------------------

    subroutine gauss_seidel_relax(Nx,Ny,dx,dy,A_xx,A_yy,A_xy,A_x,A_y,A,f,iter,u,res)
        !----------------------------------------------------------
        ! This subroutine uses Gauss-Seidel relaxation on *linear*
        ! elliptic pdes of the form:
        !
        ! A_xx*u_xx + A_yy*u_yy + A_xy*u_xy + A_x*u_x + A_y*u_y + A*u = f
        !
        ! Nx, Ny - Number of grid points along x and y directions
        ! dx, dy - Spatial step size along x and y directions
        !---------------------------------------------------------
        implicit none
        integer, intent(in) :: Nx, Ny
        real(dp), intent(in) :: dx, dy
        real(dp), intent(inout) :: A_xx(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), A_yy(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                                A_xy(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), A_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                                A_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), A(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                                f(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        integer, intent(in) :: iter
        real(dp), intent(inout) :: u(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), res(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: denom(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), omega, FD_xy_4
        integer :: i, j, it
        omega = 1.0_dp ! SOR Parameter



        !### Apply Periodic BCs
        ! Right Boundaries
        u(Nx+1:Nx+Ngz,:) = u(1:Ngz,:)
        u(:,Ny+1:Ny+Ngz) = u(:,1:Ngz)

        ! Left Boundaries
        u(1-Ngz:0,:) = u(Nx-Ngz+1:Nx,:)
        u(:,1-Ngz:0) = u(:,Ny-Ngz+1:Ny)

        ! 2nd Order FD
        denom = -2.0_dp/(dx**2)*A_xx + -2.0_dp/(dy**2)*A_yy + A

        ! 4th Order FD
        ! denom = -30.0_dp/(12.0_dp*dx**2)*A_xx + -30.0_dp/(12.0_dp*dy**2)*A_yy + A


        ! Gauss-Seidel/SOR using Finite Difference Stencils
        do it = 1, iter
            do j = 1,Ny
                do i = 1,Nx

                    ! 2nd Order Finite Differences
                    u(i,j) = (1.0_dp - omega)*u(i,j) + omega*(-A_xx(i,j)/(dx**2)*(u(i-1,j) + u(i+1,j)) &
                                    - A_yy(i,j)/(dy**2)*(u(i,j-1) + u(i,j+1)) &
                                    - A_xy(i,j)/(4.0_dp*dx*dy)*(u(i-1,j-1) - u(i+1,j-1) - u(i-1,j+1) + u(i+1,j+1)) &
                                    - A_x(i,j)/(2.0_dp*dx)*(-u(i-1,j) + u(i+1,j)) &
                                    - A_y(i,j)/(2.0_dp*dy)*(-u(i,j-1) + u(i,j+1)) &
                                    + f(i,j))/denom(i,j)

                    ! 4th Order Finite Differences
                    ! FD_xy_4 = u(-2+i,-2+j) - 8*u(-2+i,-1+j) + 8.0_dp*u(-2+i,1+j) - u(-2+i,2+j) - 8.0_dp*u(-1+i,-2+j) + 64.0_dp*u(-1+i,-1+j) &
                    !         - 64.0_dp*u(-1+i,1+j) + 8.0_dp*u(-1+i,2+j) + 8.0_dp*u(1+i,-2+j) - 64.0_dp*u(1+i,-1+j) + 64.0_dp*u(1+i,1+j) - 8.0_dp*u(1+i,2+j) &
                    !         - u(2+i,-2+j) + 8.0_dp*u(2+i,-1+j) - 8.0_dp*u(2+i,1+j) + u(2+i,2+j)

                    ! u(i,j) = (1.0_dp - omega)*u(i,j) + omega*(-A_xx(i,j)/(12.0_dp*dx**2)*(-u(i-2,j) + 16.0_dp*u(i-1,j) + 16.0_dp*u(i+1,j) - u(i+2,j)) &
                    !         - A_yy(i,j)/(12.0_dp*dy**2)*(-u(i,j-2) + 16.0_dp*u(i,j-1) + 16.0_dp*u(i,j+1) - u(i,j+2)) &
                    !         - A_xy(i,j)/(144.0_dp*dx*dy)*(FD_xy_4) &
                    !         - A_x(i,j)/(12.0_dp*dx)*(u(i-2,j) -8.0_dp*u(i-1,j) + 8.0_dp*u(i+1,j) - u(i+2,j)) &
                    !         - A_y(i,j)/(12.0_dp*dy)*(u(i,j-2) -8.0_dp*u(i,j-1) + 8.0_dp*u(i,j+1) - u(i,j+2)) &
                    !         + f(i,j))/denom(i,j)

                end do
            end do

            !### Apply Periodic BCs to new iterate
            ! Right Boundaries
            u(Nx+1:Nx+Ngz,:) = u(1:Ngz,:)
            u(:,Ny+1:Ny+Ngz) = u(:,1:Ngz)

            ! Left Boundaries
            u(1-Ngz:0,:) = u(Nx-Ngz+1:Nx,:)
            u(:,1-Ngz:0) = u(:,Ny-Ngz+1:Ny)
        end do

        ! Compute residual 
        res = 0.0_dp
        do j = 1,Ny
            do i = 1,Nx

                ! 2nd Order Finite Differences
                res(i,j) = A_xx(i,j)/(dx**2)*(u(i-1,j) - 2.0_dp*u(i,j) + u(i+1,j)) &
                        + A_yy(i,j)/(dy**2)*(u(i,j-1)  - 2.0_dp*u(i,j) + u(i,j+1)) &
                        + A_xy(i,j)/(4.0_dp*dx**2)*(u(i-1,j-1) - u(i+1,j-1) - u(i-1,j+1) + u(i+1,j+1)) &
                        + A_x(i,j)/(2.0_dp*dx)*(-u(i-1,j) + u(i+1,j)) &
                        + A_y(i,j)/(2.0_dp*dy)*(-u(i,j-1) + u(i,j+1)) &
                        + A(i,j)*u(i,j) &
                        - f(i,j)

                ! 4th Order Finite Differences
                ! FD_xy_4 = u(-2+i,-2+j) - 8*u(-2+i,-1+j) + 8.0_dp*u(-2+i,1+j) - u(-2+i,2+j) - 8.0_dp*u(-1+i,-2+j) + 64.0_dp*u(-1+i,-1+j) &
                !             - 64.0_dp*u(-1+i,1+j) + 8.0_dp*u(-1+i,2+j) + 8.0_dp*u(1+i,-2+j) - 64.0_dp*u(1+i,-1+j) + 64.0_dp*u(1+i,1+j) - 8.0_dp*u(1+i,2+j) &
                !             - u(2+i,-2+j) + 8.0_dp*u(2+i,-1+j) - 8.0_dp*u(2+i,1+j) + u(2+i,2+j)

                
                ! res(i,j) = A_xx(i,j)/(12.0_dp*dx**2)*(-u(i-2,j) + 16.0_dp*u(i-1,j) - 30.0_dp*u(i,j) + 16.0_dp*u(i+1,j) - u(i+2,j)) &
                ! + A_yy(i,j)/(12.0_dp*dy**2)*(-u(i,j-2) + 16.0_dp*u(i,j-1) - 30.0_dp*u(i,j) + 16.0_dp*u(i,j+1) - u(i,j+2)) &
                ! + A_xy(i,j)/(144.0_dp*dx*dy)*(FD_xy_4) &
                ! + A_x(i,j)/(12.0_dp*dx)*(u(i-2,j) -8.0_dp*u(i-1,j) + 8.0_dp*u(i+1,j) - u(i+2,j)) &
                ! + A_y(i,j)/(12.0_dp*dy)*(u(i,j-2) -8.0_dp*u(i,j-1) + 8.0_dp*u(i,j+1) - u(i,j+2)) &
                ! + A(i,j)*u(i,j) &
                ! - f(i,j)


            end do
        end do
    

    end subroutine gauss_seidel_relax


    !---------------------------------------------------
    ! V-Cycle and Full Multigrid (FMG) Routines 
    !---------------------------------------------------

    recursive subroutine v_cycle(Nx,Ny,dx,dy,level_max,A_xx,A_yy,A_xy,A_x,A_y,A,f,level,u,res)
        implicit none
        integer, intent(in) :: Nx, Ny, level_max
        real(dp), intent(in) :: dx, dy
        real(dp), intent(inout) :: A_xx(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), A_yy(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                                A_xy(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), A_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                                A_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), A(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                                f(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        integer, intent(in) :: level
        real(dp), intent(inout) :: u(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), res(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: error_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), res_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz)
        real(dp) :: error_fine(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: A_xx_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), A_yy_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), &
                                A_xy_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), A_x_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), &
                                A_y_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), A_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), &
                                f_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz)
        real(dp) :: c_shift

        ! If on coarsest level (level_max), solve problem "exactly" 
        ! Following Pretorius' thesis, we will just use relaxation methods with a higher iteration count to get a good approximation
        if (level == level_max) then

            call gauss_seidel_relax(Nx,Ny,dx,dy,A_xx,A_yy,A_xy,A_x,A_y,A,f,50,u,res) ! 100 iterations for coarsest problem
            ! Constant-mode correction: derivative terms annihilate constants, so
            ! L(u - c) = L u - A c. Choose c so the mean residual vanishes.
            c_shift = sum(res(1:Nx,1:Ny))/sum(A(1:Nx,1:Ny))
            u = u - c_shift
            res(1:Nx,1:Ny) = res(1:Nx,1:Ny) - A(1:Nx,1:Ny)*c_shift
            return
        end if 


        ! Relax on this level (LeVeque "Finite Difference Methods for Ordinary and Partial Differential Equations", page 107 suggests 3 iterations)
        call gauss_seidel_relax(Nx,Ny,dx,dy,A_xx,A_yy,A_xy,A_x,A_y,A,f,10,u,res) 

        ! Restrict residual to coarse grid
        call restrict_grid(Nx/2,Ny/2,res,res_coarse)
        
        ! Restrict PDE coefficients
        call restrict_grid(Nx/2,Ny/2,A_xx,A_xx_coarse)
        call restrict_grid(Nx/2,Ny/2,A_yy,A_yy_coarse)
        call restrict_grid(Nx/2,Ny/2,A_xy,A_xy_coarse)
        call restrict_grid(Nx/2,Ny/2,A_x,A_x_coarse)
        call restrict_grid(Nx/2,Ny/2,A_y,A_y_coarse)
        call restrict_grid(Nx/2,Ny/2,A,A_coarse)

        ! The source term for the error equation is the residual!
        f_coarse = res_coarse

        ! Solve the error equation on next coarser grid
        error_coarse = 0.0_dp
        call v_cycle(Nx/2,Ny/2,dx*2.0_dp,dy*2.0_dp,level_max,A_xx_coarse,A_yy_coarse,A_xy_coarse,A_x_coarse,A_y_coarse,A_coarse,f_coarse,level+1,error_coarse,res_coarse)


        ! Interpolate error to finer grid and subtract from u to improve approximation
        call interpolate_grid(Nx/2,Ny/2,error_coarse,error_fine)
        u = u - error_fine

        ! Take additional smoothing steps on current grid using new guess
        call gauss_seidel_relax(Nx,Ny,dx,dy,A_xx,A_yy,A_xy,A_x,A_y,A,f,10,u,res) 



    end subroutine v_cycle

    recursive subroutine full_multigrid(Nx,Ny,dx,dy,level_max,A_xx,A_yy,A_xy,A_x,A_y,A,f,level,u,res)
        implicit none
        integer, intent(in) :: Nx, Ny, level_max
        real(dp), intent(in) :: dx, dy
        real(dp), intent(inout) :: A_xx(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), A_yy(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                                A_xy(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), A_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                                A_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), A(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                                f(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)

        integer, intent(in) :: level
        real(dp), intent(inout) :: u(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), res(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: res_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz)
        real(dp) :: A_xx_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), A_yy_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), &
                                A_xy_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), A_x_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), &
                                A_y_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), A_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), &
                                f_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz)
        
        real(dp) :: u_coarse(1-Ngz:Nx/2+Ngz,1-Ngz:Ny/2+Ngz), u_old(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: tol, tol_iter
        integer :: iter, iter_max 

        tol = 1e-9_dp ! Residual Tolerance
        tol_iter = 1e-12_dp ! Tolerance for 
        iter = 0 ! Initial iterations
        iter_max = 1000

        ! This follows the "Full Multigrid" algorithm in LeVeque "Finite Difference Methods for Ordinary and Partial Differential Equations", page 109
        ! First, we recurse down to the *coarsest* grid and "exactly" solve the difference equation
        ! We then interpolate this coarse solution to the next child grid level and use it as an initial guess for the multigrid algorithm on this level

        ! In this case, we have a staggered v-cycle structure:
        !
        ! h-grid                x        x
        !                     /   \     /
        ! 2h-grid       x    x     x   x
        !              /  \ /       \ / 
        ! 4h-grid     x    x         x


        ! If on coarsest level (level_max), solve problem "exactly" 
        ! Following the suggsestions in Leveque's book and Pretorius' thesis, we will just use relaxation methods with a higher iteration count to get a good approximation
        ! if (level == level_max) then

        !     call gauss_seidel_relax(Nx,Ny,dx,dy,A_xx,A_yy,A_xy,A_x,A_y,A,f,100,u,res) ! 100 iterations for coarsest problem
        !     return
        ! end if 

        ! ! Restrict PDE coefficients
        ! call restrict_grid(Nx/2,Ny/2,A_xx,A_xx_coarse)
        ! call restrict_grid(Nx/2,Ny/2,A_yy,A_yy_coarse)
        ! call restrict_grid(Nx/2,Ny/2,A_xy,A_xy_coarse)
        ! call restrict_grid(Nx/2,Ny/2,A_x,A_x_coarse)
        ! call restrict_grid(Nx/2,Ny/2,A_y,A_y_coarse)
        ! call restrict_grid(Nx/2,Ny/2,A,A_coarse)
        ! call restrict_grid(Nx/2,Ny/2,f,f_coarse)


        ! ! Solve the coarse grid problem(s) recursively
        ! call full_multigrid(Nx/2,Ny/2,dx*2.0_dp,dy*2.0_dp,level_max,A_xx_coarse,A_yy_coarse,A_xy_coarse,A_x_coarse,A_y_coarse,A_coarse,f_coarse,level+1,u_coarse,res_coarse)

        
        ! ! Interpolate u_coarse onto finer child grid as initial guess for solver
        ! call interpolate_grid(Nx/2,Ny/2,u_coarse,u)

        ! Run the multigrid algorithm (V-cycle) using our improved initial guess
        if (level == 1) then
            do while (iter < iter_max)
                iter = iter + 1


                u_old = u
                call v_cycle(Nx,Ny,dx,dy,level_max,A_xx,A_yy,A_xy,A_x,A_y,A,f,level,u,res)
                ! print *, "The residual on level 1 at iteration", iter, " is ",  maxval(abs(res(1:Nx,1:Ny)))


                ! Check if the residual is below the tolerance
                if (maxval(abs(res(1:Nx,1:Ny)))<tol) then
                    ! print *, iter
                    return
                end if

                ! Check if the solution changes by less than tol_iter*u from previous iteration
                if (maxval(abs(u(1:Nx,1:Ny)-u_old(1:Nx,1:Ny)))<tol_iter*maxval(abs(u(1:Nx,1:Ny)))) then
                    ! print *, "Iteration tol"
                    ! print *, iter
                    return
                end if


                if (iter == iter_max) then
                    print *, "Max Iterations of V-Cycle reached without reaching residual tolerance!"
                    print *, "Final residual error was ", maxval(abs(res(1:Nx,1:Ny)))
                    return
                end if

            end do
        else 
            call v_cycle(Nx,Ny,dx,dy,level_max,A_xx,A_yy,A_xy,A_x,A_y,A,f,level,u,res)
        end if




    end subroutine full_multigrid


end module multigrid_mod