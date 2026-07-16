module diff_op_mod
    use real_type_mod, only: dp
    use grid_mod
    implicit none

    contains

    !############################################
    !# Finite Difference Stencils
    !############################################

    subroutine FD_C4(dx,Nx,Ngz,u,du)
        ! Inputs:            
        ! dx - The spatial step size, real(dp)
        ! Nx - The number of grid points, integer
        ! Ngz - The number of ghost points, integer
        ! u - The function to be differentiated, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        ! Output:
        ! du - The derivative, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        implicit none
        real(dp), intent(in) :: dx 
        integer, intent(in) :: Nx, Ngz 
        real(dp), intent(in) :: u(1-Ngz:Nx+Ngz,1)
        real(dp), intent(out) :: du(1-Ngz:Nx+Ngz,1)
        ! integer :: i

        ! do i = 1, Nx
        !     du(1,i) = (u(1,i-2) - 8.0_dp*u(1,i-1) + 8.0_dp*u(1,i+1) - u(1, i+2))/(12.0_dp*dx)
        ! end do

        du(:,:) = 0.0_dp

        du(1:Nx,:) = (u(-1:Nx-2,:) - 8.0_dp*u(0:Nx-1,:) + 8.0_dp*u(2:Nx+1,:) - u(3:Nx+2,:))/(12.0_dp*dx)

    
    end subroutine FD_C4



    !  function FD_C4_fun(dx,Nx,Ngz,dir,u) result(du)
    !     ! Inputs:            
    !     ! dx - The spatial step size, real(dp)
    !     ! Nx - The number of grid points, integer
    !     ! Ngz - The number of ghost points, integer
    !     ! u - The function to be differentiated, real(dp) dimension(1,1-Ngz:Nx+Ngz)
    !     ! Output:
    !     ! du - The derivative, real(dp) dimension(1,1-Ngz:Nx+Ngz)
    !     implicit none
    !     real(dp), intent(in) :: dx 
    !     integer, intent(in) :: Nx, Ngz, dir 
    !     real(dp), intent(in) :: u(1-Ngz:Nx+Ngz,1-Ngz:Nx+Ngz)
    !     real(dp) :: du(1-Ngz:Nx+Ngz,1-Ngz:Nx+Ngz)

        
    !     du(:,:) = 0.0_dp

    !     if (dir == 1) then
            
    !         du(1:Nx,:) = (u(-1:Nx-2,:) - 8.0_dp*u(0:Nx-1,:) + 8.0_dp*u(2:Nx+1,:) - u(3:Nx+2,:))/(12.0_dp*dx)

    !     else if (dir == 2) then

    !         du(:,1:Nx) = (u(:,-1:Nx-2) - 8.0_dp*u(:,0:Nx-1) + 8.0_dp*u(:,2:Nx+1) - u(:,3:Nx+2))/(12.0_dp*dx)

    !     end if

    
    !  end function FD_C4_fun


    function FD_C4_fun(dx,Nx,Ngz,dir,u) result(du)
        ! Inputs:            
        ! dx - The spatial step size, real(dp)
        ! Nx - The number of grid points, integer
        ! Ngz - The number of ghost points, integer
        ! u - The function to be differentiated, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        ! Output:
        ! du - The derivative, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        implicit none
        real(dp), intent(in) :: dx 
        integer, intent(in) :: Nx, Ngz, dir 
        real(dp), intent(in) :: u(1-Ngz:Nx+Ngz,1-Ngz:Nx+Ngz)
        real(dp) :: du(1-Ngz:Nx+Ngz,1-Ngz:Nx+Ngz)

        
        du(:,:) = 0.0_dp

        if (dir == 1) then
            
            du(1:Nx,:) = (u(-1:Nx-2,:) - 8.0_dp*u(0:Nx-1,:) + 8.0_dp*u(2:Nx+1,:) - u(3:Nx+2,:))/(12.0_dp*dx)

        else if (dir == 2) then

            du(:,1:Nx) = (u(:,-1:Nx-2) - 8.0_dp*u(:,0:Nx-1) + 8.0_dp*u(:,2:Nx+1) - u(:,3:Nx+2))/(12.0_dp*dx)

        end if

    
     end function FD_C4_fun

    !---------------------------------------------------------------------------------------------
    ! Warning: This routine is currently only set up to compute norms in the Euler equations module!
    !---------------------------------------------------------------------------------------------
    subroutine FD3_C4(dx,Nx,dir,u,du) 
        ! Inputs:            
        ! dx - The spatial step size, real(dp)
        ! Nx - The number of grid points, integer
        ! Ngz - The number of ghost points, integer
        ! dir - The coordinate direction to differentiate along 1 - x, 2 -y
        ! u - The function to be differentiated, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        ! Output:
        ! du - The derivative, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        implicit none
        real(dp), intent(in) :: dx 
        integer, intent(in) :: Nx, dir 
        real(dp), intent(in) :: u(6,1:Nx,1:Nx,3)
        real(dp), intent(out) :: du(6,1:Nx,1:Nx,3)
        integer :: p

        ! do i = 1, Nx
        !     du(1,i) = (u(1,i-2) - 8.0_dp*u(1,i-1) + 8.0_dp*u(1,i+1) - u(1, i+2))/(12.0_dp*dx)
        ! end do

        du(:,:,:,:) = 0.0_dp

        if (dir == 1) then
            do p = 1,6
                du(p,4:Nx-3,:,:) = ((1.0_dp)/(8.0_dp)*u(p,1:Nx-6,:,:) - u(p,2:Nx-5,:,:) + (13.0_dp)/(8.0_dp)*u(p,3:Nx-4,:,:) - (13.0_dp)/(8.0_dp)*u(p,5:Nx-2,:,:) &
                                + 1.0_dp*u(p,6:Nx-1,:,:) - (1.0_dp)/(8.0_dp)*u(p,7:Nx,:,:))/(dx**(3))

                ! One-sided differences at boundaries
                du(p,1,:,:) = (-49.0_dp/8.0_dp*u(p,1,:,:) + 29.0_dp*u(p,2,:,:) - 461.0_dp/8.0_dp*u(p,3,:,:) + 62.0_dp*u(p,4,:,:) &
                                -307.0_dp/8.0_dp*u(p,5,:,:) + 13.0_dp*u(p,6,:,:) - 15.0_dp/8.0_dp*u(p,7,:,:))/(dx**3)
                du(p,2,:,:) = (-49.0_dp/8.0_dp*u(p,2,:,:) + 29.0_dp*u(p,3,:,:) - 461.0_dp/8.0_dp*u(p,4,:,:) + 62.0_dp*u(p,5,:,:) &
                                -307.0_dp/8.0_dp*u(p,6,:,:) + 13.0_dp*u(p,7,:,:) - 15.0_dp/8.0_dp*u(p,8,:,:))/(dx**3)
                du(p,3,:,:) = (-49.0_dp/8.0_dp*u(p,3,:,:) + 29.0_dp*u(p,4,:,:) - 461.0_dp/8.0_dp*u(p,5,:,:) + 62.0_dp*u(p,6,:,:) &
                                -307.0_dp/8.0_dp*u(p,7,:,:) + 13.0_dp*u(p,8,:,:) - 15.0_dp/8.0_dp*u(p,9,:,:))/(dx**3)

                du(p,Nx-2,:,:) = (49.0_dp/8.0_dp*u(p,Nx-2,:,:) - 29.0_dp*u(p,Nx-3,:,:) + 461.0_dp/8.0_dp*u(p,Nx-4,:,:) - 62.0_dp*u(p,Nx-5,:,:) &
                                + 307.0_dp/8.0_dp*u(p,Nx-6,:,:) - 13.0_dp*u(p,Nx-7,:,:) + 15.0_dp/8.0_dp*u(p,Nx-8,:,:))/(dx**3)
                du(p,Nx-1,:,:) = (49.0_dp/8.0_dp*u(p,Nx-1,:,:) - 29.0_dp*u(p,Nx-2,:,:) + 461.0_dp/8.0_dp*u(p,Nx-3,:,:) - 62.0_dp*u(p,Nx-4,:,:) &
                                + 307.0_dp/8.0_dp*u(p,Nx-5,:,:) - 13.0_dp*u(p,Nx-6,:,:) + 15.0_dp/8.0_dp*u(p,Nx-7,:,:))/(dx**3)
                du(p,Nx,:,:) = (49.0_dp/8.0_dp*u(p,Nx,:,:) - 29.0_dp*u(p,Nx-1,:,:) + 461.0_dp/8.0_dp*u(p,Nx-2,:,:) - 62.0_dp*u(p,Nx-3,:,:) &
                                + 307.0_dp/8.0_dp*u(p,Nx-4,:,:) - 13.0_dp*u(p,Nx-5,:,:) + 15.0_dp/8.0_dp*u(p,Nx-6,:,:))/(dx**3)
            end do

        elseif (dir == 2) then
            do p = 1,6
                du(p,:,4:Nx-3,:) = ((1.0_dp)/(8.0_dp)*u(p,:,1:Nx-6,:) - u(p,:,2:Nx-5,:) + (13.0_dp)/(8.0_dp)*u(p,:,3:Nx-4,:) - (13.0_dp)/(8.0_dp)*u(p,:,5:Nx-2,:) &
                                + 1.0_dp*u(p,:,6:Nx-1,:) - (1.0_dp)/(8.0_dp)*u(p,:,7:Nx,:))/(dx**(3))


                du(p,:,1,:) = (-49.0_dp/8.0_dp*u(p,:,1,:) + 29.0_dp*u(p,:,2,:) - 461.0_dp/8.0_dp*u(p,:,3,:) + 62.0_dp*u(p,:,4,:) &
                                -307.0_dp/8.0_dp*u(p,:,5,:) + 13.0_dp*u(p,:,6,:) - 15.0_dp/8.0_dp*u(p,:,7,:))/(dx**3)
                du(p,:,2,:) = (-49.0_dp/8.0_dp*u(p,:,2,:) + 29.0_dp*u(p,:,3,:) - 461.0_dp/8.0_dp*u(p,:,4,:) + 62.0_dp*u(p,:,5,:) &
                                -307.0_dp/8.0_dp*u(p,:,6,:) + 13.0_dp*u(p,:,7,:) - 15.0_dp/8.0_dp*u(p,:,8,:))/(dx**3)
                du(p,:,3,:) = (-49.0_dp/8.0_dp*u(p,:,3,:) + 29.0_dp*u(p,:,4,:) - 461.0_dp/8.0_dp*u(p,:,5,:) + 62.0_dp*u(p,:,6,:) &
                                -307.0_dp/8.0_dp*u(p,:,7,:) + 13.0_dp*u(p,:,8,:) - 15.0_dp/8.0_dp*u(p,:,9,:))/(dx**3)

                du(p,:,Nx-2,:) = (49.0_dp/8.0_dp*u(p,:,Nx-2,:) - 29.0_dp*u(p,:,Nx-3,:) + 461.0_dp/8.0_dp*u(p,:,Nx-4,:) - 62.0_dp*u(p,:,Nx-5,:) &
                                + 307.0_dp/8.0_dp*u(p,:,Nx-6,:) - 13.0_dp*u(p,:,Nx-7,:) + 15.0_dp/8.0_dp*u(p,:,Nx-8,:))/(dx**3)
                du(p,:,Nx-1,:) = (49.0_dp/8.0_dp*u(p,:,Nx-1,:) - 29.0_dp*u(p,:,Nx-2,:) + 461.0_dp/8.0_dp*u(p,:,Nx-3,:) - 62.0_dp*u(p,:,Nx-4,:) &
                                + 307.0_dp/8.0_dp*u(p,:,Nx-5,:) - 13.0_dp*u(p,:,Nx-6,:) + 15.0_dp/8.0_dp*u(p,:,Nx-7,:))/(dx**3)
                du(p,:,Nx,:) = (49.0_dp/8.0_dp*u(p,:,Nx,:) - 29.0_dp*u(p,:,Nx-1,:) + 461.0_dp/8.0_dp*u(p,:,Nx-2,:) - 62.0_dp*u(p,:,Nx-3,:) &
                                + 307.0_dp/8.0_dp*u(p,:,Nx-4,:) - 13.0_dp*u(p,:,Nx-5,:) + 15.0_dp/8.0_dp*u(p,:,Nx-6,:))/(dx**3)
            end do
        end if

    
    end subroutine FD3_C4


    !############################################
    !# Polynomial Reconstruction Operators
    !############################################

    !------------------------------------------------
    ! Piecewise Linear Reconstruction (2nd Order)
    !------------------------------------------------

    ! This code should be changed to use loops like the WENO5 reconstruction
    ! so it doesn't have to initialise the arrays ratio_x/y and phi
    ! This might make it faster...

    subroutine linear_reconstruct(Nvar,cgrid,u,u_plus_x,u_minus_x,u_plus_y,u_minus_y)
        implicit none
        type(grid), intent(in) :: cgrid
        integer, intent(in) :: Nvar
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), intent(out) :: u_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp) :: ratio_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    ratio_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                     phi(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        integer :: Nx, Ny, Ngz 


        ! Initialise arrays to zero
        ratio_x = 0.0_dp
        ratio_y = 0.0_dp
        phi = 0.0_dp
        u_plus_x = 0.0_dp
        u_minus_x = 0.0_dp
        u_plus_y = 0.0_dp
        u_minus_y = 0.0_dp

        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        ! Compute ratio of slopes for limiter along x-direction
        ! NB: We add small number to the denominator to 
        ! stop NaN issues when neighbouring points are close to equal
        ratio_x(0:Nx+1,:,:) = (u(0:Nx+1,:,:) - u(-1:Nx,:,:))/(u(1:Nx+2,:,:) - u(0:Nx+1,:,:) + 1e-16_dp) 

        ! Minmod limiter
        phi = max(0.0_dp,min(1.0_dp,ratio_x))

        ! Superbee limiter
        ! phi = max(0.0_dp,min(2*ratio_x,1.0_dp),min(ratio_x,2.0_dp))

        ! van Leer limiter
        ! phi = (ratio_x + abs(ratio_x))/(1+abs(ratio_x))

        ! Compute the slope-limited reconstruction
        u_minus_x(-1:Nx+1,:,:) = u(-1:Nx+1,:,:) + 0.5_dp*phi(-1:Nx+1,:,:)*(u(0:Nx+2,:,:) - u(-1:Nx+1,:,:))

        u_plus_x(-1:Nx,:,:) = u(0:Nx+1,:,:) - 0.5_dp*phi(0:Nx+1,:,:)*(u(1:Nx+2,:,:) - u(0:Nx+1,:,:))

        ! u_minus_x(1-Ngz:Nx+Ngz,:,:) = u(1-Ngz:Nx+Ngz,:,:)

        ! u_plus_x(1-Ngz:Nx+Ngz-1,:,:) = u(1-Ngz+1:Nx+Ngz,:,:)


        ! Repeat for y-direction
        ratio_y(:,0:Ny+1,:) = (u(:,0:Ny+1,:) - u(:,-1:Ny,:))/(u(:,1:Ny+2,:) - u(:,0:Ny+1,:) + 1e-16_dp) 

        ! Minmod limiter
        phi = max(0.0_dp,min(1.0_dp,ratio_y))

        ! Superbee limiter
        ! phi = max(0.0_dp,min(2*ratio_y,1.0_dp),min(ratio_y,2.0_dp))

        ! van Leer limiter
        ! phi = (ratio_y + abs(ratio_y))/(1+abs(ratio_y))

        ! Compute the slope-limited reconstruction
        u_minus_y(:,-1:Ny+1,:) = u(:,-1:Ny+1,:) + 0.5_dp*phi(:,-1:Ny+1,:)*(u(:,0:Ny+2,:) - u(:,-1:Ny+1,:))

        u_plus_y(:,-1:Ny,:) = u(:,0:Ny+1,:) - 0.5_dp*phi(:,0:Ny+1,:)*(u(:,1:Ny+2,:) - u(:,0:Ny+1,:))

        ! u_minus_y(:,1-Ngz:Ny+Ngz,:) = u(:,1-Ngz:Ny+Ngz,:)

        ! u_plus_y(:,1-Ngz:Ny+Ngz-1,:) = u(:,1-Ngz+1:Ny+Ngz,:)

    end subroutine linear_reconstruct


    !---------------------------------------------
    ! WENO5 Reconstruction (5th Order) 
    !---------------------------------------------
    
    ! Note that fifth-order reconstruction 
    ! requires 3 ghost points on each side!

    ! See Zhang, Y-T., and C-W. Shu. "ENO and WENO schemes",
    ! Handbook of numerical analysis, vol. 17, pp. 103-122. Elsevier, 2016.
    ! for details on stencil formulas


    subroutine WENO5_reconstruct(Nvar,cgrid,u,u_plus_x,u_minus_x,u_plus_y,u_minus_y)
        implicit none
        type(grid), intent(in) :: cgrid
        integer, intent(in) :: Nvar
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), intent(out) :: u_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Check number of ghost points
        if (cgrid%Ngz < 3) then
            print *, "ERROR: Three or more ghost points required for fifth-order reconstruction!"
            print *, "Terminating program..."
            stop
        end if

        call WENO5_left(Nvar,cgrid,u,u_minus_x,u_minus_y)
        call WENO5_right(Nvar,cgrid,u,u_plus_x,u_plus_y)

    end subroutine WENO5_reconstruct

    subroutine WENO5_left(Nvar,cgrid,u,u_minus_x,u_minus_y)
        implicit none
        type(grid), intent(in) :: cgrid
        integer, intent(in) :: Nvar
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), intent(out) :: u_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Grid vars
        integer :: Nx, Ny, Ngz, i, j, k

        ! Reconstruction Stencils                        
        real(dp) :: u0, u1, u2

        ! Weights                        
        real(dp) :: w0, w1, w2

        ! Smoothness Indicators and related parameters   
        real(dp) :: alpha0, alpha1, alpha2, alphasum

        real(dp) :: beta0, beta1, beta2
        real(dp), parameter :: d0 = 3.0_dp/10.0_dp, d1 = 3.0_dp/5.0_dp, d2 = 1.0_dp/10.0_dp

        ! Small parameter to avoid division by zero errors
        real(dp), parameter :: eps = 1e-6_dp

        ! Initialise arrays to zero
        u0 = 0.0_dp
        u1 = 0.0_dp
        u2 = 0.0_dp
        w0 = 0.0_dp
        w1 = 0.0_dp
        w2 = 0.0_dp
        alpha0 = 0.0_dp
        alpha1 = 0.0_dp
        alpha2 = 0.0_dp
        alphasum = 0.0_dp
        beta0 = 0.0_dp
        beta1 = 0.0_dp
        beta2 = 0.0_dp
        u_minus_x = 0.0_dp
        u_minus_y = 0.0_dp

        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        !######## Reconstruction along x-direction ###########

        ! Calculate Reconstruction Stencils

        
        do k = 1, Nvar
            do j = 1,Ny
                do i = 0,Nx+1

                    u0 = 1.0_dp/3.0_dp*u(i,j,k) + 5.0_dp/6.0_dp*u(i+1,j,k) - 1.0_dp/6.0_dp*u(i+2,j,k)

                    u1 = -1.0_dp/6.0_dp*u(i-1,j,k) + 5.0_dp/6.0_dp*u(i,j,k) + 1.0_dp/3.0_dp*u(i+1,j,k)

                    u2 = 1.0_dp/3.0_dp*u(i-2,j,k) - 7.0_dp/6.0_dp*u(i-1,j,k) + 11.0_dp/6.0_dp*u(i,j,k)

                    ! Calculate smoothness indicators and weights

                    beta0 = 1.0_dp/4.0_dp*(3.0_dp*u(i,j,k) - 4.0_dp*u(i+1,j,k) + u(i+2,j,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i,j,k) - 2.0_dp*u(i+1,j,k) + u(i+2,j,k))**(2) 

                    beta1 = 1.0_dp/4.0_dp*(u(i+1,j,k) - u(i-1,j,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i-1,j,k) - 2.0_dp*u(i,j,k) + u(i+1,j,k))**(2) 


                    beta2 = 1.0_dp/4.0_dp*(u(i-2,j,k) -4.0_dp*u(i-1,j,k) + 3.0_dp*u(i,j,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i-2,j,k) - 2.0_dp*u(i-1,j,k) + u(i,j,k))**(2) 

                                        
                    alpha0 = d0/(eps + beta0)**(2)
                    alpha1 = d1/(eps + beta1)**(2)
                    alpha2 = d2/(eps + beta2)**(2)

                    alphasum = alpha0 + alpha1 + alpha2

                    w0 = alpha0/alphasum
                    w1 = alpha1/alphasum
                    w2 = alpha2/alphasum

                    ! Calculate Reconstruction at interfaces

                    u_minus_x(i,j,k) = w0*u0 + w1*u1 + w2*u2

                end do
            end do
        end do


        !######## Reconstruction along y-direction ###########

        do k = 1, Nvar
            do j = 0,Ny+1
                do i = 1,Nx

                    ! Calculate Reconstruction Stencils

                    u0 = 1.0_dp/3.0_dp*u(i,j,k) + 5.0_dp/6.0_dp*u(i,j+1,k) - 1.0_dp/6.0_dp*u(i,j+2,k)

                    u1 = -1.0_dp/6.0_dp*u(i,j-1,k) + 5.0_dp/6.0_dp*u(i,j,k) + 1.0_dp/3.0_dp*u(i,j+1,k)

                    u2 = 1.0_dp/3.0_dp*u(i,j-2,k) - 7.0_dp/6.0_dp*u(i,j-1,k) + 11.0_dp/6.0_dp*u(i,j,k)

                    ! Calculate smoothness indicators and weights

                    beta0 = 1.0_dp/4.0_dp*(3.0_dp*u(i,j,k) -4.0_dp*u(i,j+1,k) + u(i,j+2,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i,j,k) - 2.0_dp*u(i,j+1,k) + u(i,j+2,k))**(2) 

                    beta1 = 1.0_dp/4.0_dp*(u(i,j+1,k) - u(i,j-1,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i,j-1,k) - 2.0_dp*u(i,j,k) + u(i,j+1,k))**(2) 


                    beta2 = 1.0_dp/4.0_dp*(u(i,j-2,k) -4.0_dp*u(i,j-1,k) + 3.0_dp*u(i,j,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i,j-2,k) - 2.0_dp*u(i,j-1,k) + u(i,j,k))**(2) 

                                        
                    alpha0 = d0/(eps + beta0)**(2)
                    alpha1 = d1/(eps + beta1)**(2)
                    alpha2 = d2/(eps + beta2)**(2)

                    alphasum = alpha0 + alpha1 + alpha2

                    w0 = alpha0/alphasum
                    w1 = alpha1/alphasum
                    w2 = alpha2/alphasum

                    ! Calculate Reconstruction at interfaces

                    u_minus_y(i,j,k) = w0*u0 + w1*u1 + w2*u2

                end do
            end do
        end do
    
    end subroutine WENO5_left

    subroutine WENO5_right(Nvar,cgrid,u,u_plus_x,u_plus_y)
        implicit none
        type(grid), intent(in) :: cgrid
        integer, intent(in) :: Nvar
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), intent(out) :: u_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Grid vars
        integer :: Nx, Ny, Ngz, i, j, k

        ! Reconstruction Stencils                        
        real(dp) :: u0, u1, u2

        ! Weights                        
        real(dp) :: w0, w1, w2

        ! Smoothness Indicators and related parameters   
        real(dp) :: alpha0, alpha1, alpha2, alphasum

        real(dp) :: beta0, beta1, beta2
        real(dp), parameter :: d0 = 3.0_dp/10.0_dp, d1 = 3.0_dp/5.0_dp, d2 = 1.0_dp/10.0_dp
        ! real(dp), parameter :: d0 = 1.0_dp/10.0_dp, d1 = 3.0_dp/5.0_dp, d2 = 3.0_dp/10.0_dp

        ! Small parameter to avoid division by zero errors
        real(dp), parameter :: eps = 1e-6_dp

        ! Initialise arrays to zero
        u0 = 0.0_dp
        u1 = 0.0_dp
        u2 = 0.0_dp
        w0 = 0.0_dp
        w1 = 0.0_dp
        w2 = 0.0_dp
        alpha0 = 0.0_dp
        alpha1 = 0.0_dp
        alpha2 = 0.0_dp
        alphasum = 0.0_dp
        beta0 = 0.0_dp
        beta1 = 0.0_dp
        beta2 = 0.0_dp
        u_plus_x = 0.0_dp
        u_plus_y = 0.0_dp

        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        !######## Reconstruction along x-direction ###########

        ! Calculate Reconstruction Stencils

        
        do k = 1, Nvar
            do j = 1,Ny
                do i = 0,Nx

                    u0 = 1.0_dp/3.0_dp*u(i+1,j,k) + 5.0_dp/6.0_dp*u(i,j,k) - 1.0_dp/6.0_dp*u(i-1,j,k)

                    u1 = -1.0_dp/6.0_dp*u(i+2,j,k) + 5.0_dp/6.0_dp*u(i+1,j,k) + 1.0_dp/3.0_dp*u(i,j,k)

                    u2 = 1.0_dp/3.0_dp*u(i+3,j,k) - 7.0_dp/6.0_dp*u(i+2,j,k) + 11.0_dp/6.0_dp*u(i+1,j,k)

                    ! Calculate smoothness indicators and weights

                    beta0 = 1.0_dp/4.0_dp*(3.0_dp*u(i+1,j,k) - 4.0_dp*u(i,j,k) + u(i-1,j,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i+1,j,k) - 2.0_dp*u(i,j,k) + u(i-1,j,k))**(2) 

                    beta1 = 1.0_dp/4.0_dp*(u(i,j,k) - u(i+2,j,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i+2,j,k) - 2.0_dp*u(i+1,j,k) + u(i,j,k))**(2) 


                    beta2 = 1.0_dp/4.0_dp*(u(i+3,j,k) -4.0_dp*u(i+2,j,k) + 3.0_dp*u(i+1,j,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i+3,j,k) - 2.0_dp*u(i+2,j,k) + u(i+1,j,k))**(2) 

                                        
                    alpha0 = d0/(eps + beta0)**(2)
                    alpha1 = d1/(eps + beta1)**(2)
                    alpha2 = d2/(eps + beta2)**(2)

                    alphasum = alpha0 + alpha1 + alpha2

                    w0 = alpha0/alphasum
                    w1 = alpha1/alphasum
                    w2 = alpha2/alphasum

                    ! Calculate Reconstruction at interfaces

                    u_plus_x(i,j,k) = w0*u0 + w1*u1 + w2*u2

                end do
            end do
        end do


        !######## Reconstruction along y-direction ###########

        do k = 1, Nvar
            do j = 0,Ny
                do i = 1,Nx

                    ! Calculate Reconstruction Stencils

                    u0 = 1.0_dp/3.0_dp*u(i,j+1,k) + 5.0_dp/6.0_dp*u(i,j,k) - 1.0_dp/6.0_dp*u(i,j-1,k)

                    u1 = -1.0_dp/6.0_dp*u(i,j+2,k) + 5.0_dp/6.0_dp*u(i,j+1,k) + 1.0_dp/3.0_dp*u(i,j,k)

                    u2 = 1.0_dp/3.0_dp*u(i,j+3,k) - 7.0_dp/6.0_dp*u(i,j+2,k) + 11.0_dp/6.0_dp*u(i,j+1,k)

                    ! Calculate smoothness indicators and weights

                    beta0 = 1.0_dp/4.0_dp*(3.0_dp*u(i,j+1,k) -4.0_dp*u(i,j,k) + u(i,j-1,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i,j+1,k) - 2.0_dp*u(i,j,k) + u(i,j-1,k))**(2) 

                    beta1 = 1.0_dp/4.0_dp*(u(i,j,k) - u(i,j+2,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i,j+2,k) - 2.0_dp*u(i,j+1,k) + u(i,j,k))**(2) 


                    beta2 = 1.0_dp/4.0_dp*(u(i,j+3,k) -4.0_dp*u(i,j+2,k) + 3.0_dp*u(i,j+1,k))**(2) &
                                        + 13.0_dp/12.0_dp*(u(i,j+3,k) - 2.0_dp*u(i,j+2,k) + u(i,j+1,k))**(2) 

                                        
                    alpha0 = d0/(eps + beta0)**(2)
                    alpha1 = d1/(eps + beta1)**(2)
                    alpha2 = d2/(eps + beta2)**(2)

                    alphasum = alpha0 + alpha1 + alpha2

                    w0 = alpha0/alphasum
                    w1 = alpha1/alphasum
                    w2 = alpha2/alphasum

                    ! Calculate Reconstruction at interfaces

                    u_plus_y(i,j,k) = w0*u0 + w1*u1 + w2*u2

                end do
            end do
        end do

    end subroutine WENO5_right



    !############################################
    !# Flux Computation
    !############################################


    !---------------------------------------------
    ! Central Upwind/Local Lax-Friedrichs
    !---------------------------------------------

    subroutine local_lax_friedrichs(cgrid,Nvar_local,flux_plus,flux_minus,cons_plus,cons_minus,char_speed,flux)
        implicit none
        type(grid) ::  cgrid
        integer, intent(in) :: Nvar_local
        real(dp), intent(in) :: flux_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local), flux_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local)
        real(dp), intent(in) :: cons_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local), cons_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local)
        real(dp), intent(in) :: char_speed(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp), intent(out) :: flux(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local)
        integer :: i, Nx, Ny

        flux = 0.0_dp
        Nx = cgrid%Nx
        Ny = cgrid%Ny

        do i = 1, Nvar_local
            flux(0:Nx,0:Ny,i) = 0.5_dp*( (flux_plus(0:Nx,0:Ny,i) + flux_minus(0:Nx,0:Ny,i))  - char_speed(0:Nx,0:Ny)*(cons_plus(0:Nx,0:Ny,i)  - cons_minus(0:Nx,0:Ny,i))) ! Future flux

            ! flux(:,:,i) = 0.5_dp*( (flux_plus(:,:,i) + flux_minus(:,:,i))  + char_speed(:,:)*(cons_plus(:,:,i)  - cons_minus(:,:,i))) ! Past flux
        end do

    end subroutine local_lax_friedrichs



end module diff_op_mod