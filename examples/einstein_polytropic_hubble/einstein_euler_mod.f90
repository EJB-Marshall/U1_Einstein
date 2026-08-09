module einstein_euler_mod
    use real_type_mod, only: dp
    use pde_system_mod
    use grid_mod
    use diff_op_mod
    use read_parameters_mod, only: aux1, aux2
    use multigrid_mod
    use timestepping_mod, only: KO_Diss_Filter
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)


    type, extends(pde_system) :: einstein_euler
    real(dp) :: K ! Polytropic Parameter
    real(dp) :: n ! Polytropic Index
    real(dp), allocatable :: pressure(:,:) ! Pressure guess for primitive recovery
    ! real(dp), allocatable :: lapse(:,:) ! Lapse guess for CMC elliptic equation
    real(dp), allocatable :: H

    contains 

    procedure :: system_init => einstein_euler_init
    procedure :: compute_rhs => einstein_euler_compute_rhs
    procedure :: apply_BCs => einstein_euler_apply_BCs
    procedure :: conserved_to_primitive
    procedure :: primitive_to_conserved
    procedure :: compute_fluid_flux_F1
    procedure :: compute_fluid_flux_F2
    procedure :: compute_sources
    procedure :: compute_characteristic_speeds_x1
    procedure :: compute_characteristic_speeds_x2
    procedure :: compute_CMC_lapse


    end type einstein_euler


    contains

    !########################################################
    !# Initialise System
    !########################################################

    subroutine einstein_euler_init(this,cgrid)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        ! integer :: i
        ! real(dp) :: dx


        ! Setup number of variables:
        this%Nvar = 22
        this%K = aux1
        this%n = aux2

        ! Allocate initial guess for the pressure
        allocate(this%pressure(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz))
        this%pressure = 1.0_dp

        ! Allocate initial guess for the lapse (Only needed for CMC slicing!)
        allocate(this%lapse(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz))
        this%lapse = -1.0_dp


        ! Allocate value of H
        this%H = 0.0_dp
    
    end subroutine einstein_euler_init


    !########################################################
    !# Apply Boundary Conditions
    !########################################################

    subroutine einstein_euler_apply_BCs(this,cgrid,u)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(inout) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        integer :: Nx, Ny, Ngz

        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        !-------------------------
        ! Periodic BCs
        !-------------------------

        ! Right Boundaries
        u(Nx+1:Nx+Ngz,:,:) = u(1:Ngz,:,:)
        u(:,Ny+1:Ny+Ngz,:) = u(:,1:Ngz,:)

        ! Left Boundaries
        u(1-Ngz:0,:,:) = u(Nx-Ngz+1:Nx,:,:)
        u(:,1-Ngz:0,:) = u(:,Ny-Ngz+1:Ny,:)

    
    end subroutine einstein_euler_apply_BCs



    !########################################################
    !# Convert between Primitive and Conserved Variables
    !########################################################

    subroutine conserved_to_primitive(this,cgrid,t,cons,prims)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: cons(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp), intent(out) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: nu1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz),&
                    Gamma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    mu(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    res(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: K, n, dx, dy, res_L2
        real(dp) :: mu_star(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Gamma2_star(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    p_new(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    p_old(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    p_fun(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    dp_fun(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    H
        integer :: l, Nx, Ngz, max_iterations
        logical :: converged(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)


        !------------ Recover Fluid Variables ---------------

        K = this%K
        n = this%n
        Nx = cgrid%Nx
        Ngz = cgrid%Ngz
        dx = cgrid%dx
        dy = cgrid%dy

        ! P = K\mu^{\frac{n+1}{n}}(3H^{2})^{\frac{1}{n}} (i.e. p is the *expansion normalised* pressre)
        p_old = this%pressure
        p_new = this%pressure

        ! Value of H for CMC slicing
        H = this%H
    

        converged = .False.

        ! Newton-Raphson Iteration
        max_iterations = 10000
        do l = 1, max_iterations

            where (.not. converged)
                ! Compute mu_star
                Gamma2_star = 1.0_dp/(1.0_dp - (cons(:,:,2)**2 + cons(:,:,3)**2 + cons(:,:,4)**2)/((cons(:,:,1) + p_old))**(2))
                mu_star = (cons(:,:,1) + p_old*(1.0_dp - Gamma2_star))/Gamma2_star

                ! Compute pressure function and derivative
                p_fun = p_old - K*(3.0_dp*H**2)**(1/n)*mu_star**((n+1.0_dp)/(n))

                dp_fun = 1.0_dp -(K*(3.0_dp*H**2)**(1/n)*(n +1.0_dp)/(n)*mu_star**(1.0_dp/n)*(cons(:,:,2)**2 + cons(:,:,3)**2 + cons(:,:,4)**2))&
                            /((cons(:,:,1) + p_old)**(2.0_dp))

                ! Newton update
                p_new = p_old - p_fun/dp_fun
            end where
        
            where (abs(p_new - p_old) < 1e-12_dp) converged = .true.

            if (all(converged)) then
                exit
            end if

            where (.not. converged) p_old = p_new

            if (l == max_iterations) then

                print *, "Max iterations reached without convergence!"
                stop

            end if


        end do

        
        ! Update guess for next iteration
        this%pressure = p_new

        ! Compute primitives
        nu1 = cons(:,:,2)/(cons(:,:,1) + p_new)
        nu2 = cons(:,:,3)/(cons(:,:,1) + p_new)
        nu3 = cons(:,:,4)/(cons(:,:,1) + p_new)
        Gamma2 = 1.0_dp/(1.0_dp - (nu1**2 + nu2**2 + nu3**2))
        mu = (cons(:,:,1) + p_new*(1.0_dp-Gamma2))/Gamma2


        ! Update primitives array
        prims(:,:,1) = mu
        prims(:,:,2) = nu1
        prims(:,:,3) = nu2
        prims(:,:,4) = nu3

    end subroutine conserved_to_primitive


    subroutine primitive_to_conserved(this,cgrid,t,prims,cons)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp), intent(out) :: cons(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: mu, nu1, nu2, nu3, nu_norm, Gamma2, pressure, H
        integer :: i, j, Nx, Ny, Ngz

        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        H = this%H ! H defined by CMC Slicing

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                mu = prims(i,j,1)
                nu1 = prims(i,j,2)
                nu2 = prims(i,j,3)
                nu3 = prims(i,j,4)

                nu_norm = nu1**2 + nu2**2 + nu3**2
                Gamma2 = 1.0_dp/(1.0_dp - nu_norm)
                pressure = this%K*(3.0_dp*H**2)**(1/this%n)*mu**((1.0_dp + this%n)/this%n)

                cons(i,j,1) = Gamma2*(mu + pressure) - pressure
                cons(i,j,2) = Gamma2*(mu + pressure)*nu1
                cons(i,j,3) = Gamma2*(mu + pressure)*nu2
                cons(i,j,4) = Gamma2*(mu + pressure)*nu3

            end do
        end do



    end subroutine primitive_to_conserved


    !########################################################
    !# Solve Elliptic Equation for Lapse (CMC Slicing Only!)
    !########################################################

    ! subroutine compute_CMC_lapse(this,t,cgrid,u,prims,lapse)
    !     implicit none
    !     class(einstein_euler), intent(inout) :: this
    !     type(grid), intent(in) :: cgrid
    !     real(dp), intent(in) :: t
    !     real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
    !     real(dp), intent(out) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4) ! Primitive matter variables
    !     real(dp), intent(out) :: lapse(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

    !     ! Frame Variables
    !     real(dp) :: E11(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E12(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 E13(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E21(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 E22(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E23(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 E33(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

    !     ! Gravitational Variables
    !     real(dp) :: Sigma_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Sigma_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 Sigma_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Sigma3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 Sigma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), N_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 N_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Nhat(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 Ahat1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Ahat2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 H

    !     ! Matter/Fluid Variables
    !     real(dp) :: T_00(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_01(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 T_02(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_03(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz) ! Stress-Energy components with both indices up!
    !     real(dp) :: mu(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 nu2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 nu_norm(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Gamma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), pressure(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), K, n


    !     ! Stress-Energy Tensor Components (Indices Down!)
    !     real(dp) :: T_11_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz),&
    !                 T_22_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz),&
    !                 T_33_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)


    !     ! SOR Iteration Coefficients/Variables
    !     real(dp) :: A1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 A2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 A3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 A4(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 A5(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 A6(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 denom(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 res(1:cgrid%Nx,1:cgrid%Ny), &
    !                 lapse0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
    !                 omega, tol, res_L2
    !     integer :: iter, iter_max, i, j


    !     ! Define parameters for frequently used square roots etc.
    !     real(dp), parameter :: Sqrt3 = sqrt(3.0_dp), TwoSqrt3 = 2.0_dp*sqrt(3.0_dp)
    !     real(dp) :: dx, dy
    !     integer :: Nx, Ny, Ngz
        
    !     dx = cgrid%dx
    !     dy = cgrid%dy
    !     Nx = cgrid%Nx
    !     Ny = cgrid%Ny
    !     Ngz = cgrid%Ngz


    !     ! Assign solution variables
    !     E11 = u(:,:,1)
    !     E12 = u(:,:,2)
    !     E13 = u(:,:,3)
    !     E21 = u(:,:,4)
    !     E22 = u(:,:,5)
    !     E23 = u(:,:,6)
    !     E33 = u(:,:,7)
    !     Sigma_plus = u(:,:,8)
    !     Sigma_minus = u(:,:,9)
    !     Sigma_times = u(:,:,10)
    !     Sigma2 = u(:,:,11)
    !     Sigma3 = u(:,:,12)
    !     Ahat1 = u(:,:,13)
    !     Ahat2 = u(:,:,14)
    !     Nhat = u(:,:,15)
    !     N_plus = u(:,:,16)
    !     N_times = u(:,:,17)
    !     T_00 = u(:,:,18)
    !     T_01 = u(:,:,19)
    !     T_02 = u(:,:,20)
    !     T_03 = u(:,:,21)
    !     mu = prims(:,:,1)
    !     nu1 = prims(:,:,2)
    !     nu2 = prims(:,:,3)
    !     nu3 = prims(:,:,4)

    !     ! Auxiliary Fluid Variables
    !     nu_norm = nu1**2 + nu2**2 + nu3**2
    !     Gamma2 = 1.0_dp/(1.0_dp - nu_norm)
    !     K = this%K
    !     n = this%n
    !     H = this%H
    !     pressure = K*(3*H**2)**(1/n)*mu**((n + 1.0_dp)/n)
        

    !     ! ! Compute *Total* Stress-Energy Tensor Components (Both indices down!)
    !     T_11_down = Gamma2*(mu + pressure)*nu1**2 + pressure
    !     T_22_down = Gamma2*(mu + pressure)*nu2**2 + pressure
    !     T_33_down = Gamma2*(mu + pressure)*nu3**2 + pressure
    !     ! T_11_down = 0.0_dp
    !     ! T_22_down = 0.0_dp
    !     ! T_33_down = 0.0_dp


    !     ! Compute Iteration Coefficients
    !     A1 = E11**2 + E21**2
    !     A2 = E12**2 + E22**2
    !     A3 = 2.0_dp*(E11*E12 + E21*E22)
    !     A4 = E11*FD_C2_fun(dx,Nx,Ngz,1,E11) + E12*FD_C2_fun(dx,Nx,Ngz,2,E11) + E21*FD_C2_fun(dx,Nx,Ngz,1,E21) + E22*FD_C2_fun(dx,Nx,Ngz,2,E21) &
    !         - TwoSqrt3*E11*Ahat1 - TwoSqrt3*E21*Ahat2
    !     A5 = E11*FD_C2_fun(dx,Nx,Ngz,1,E12) + E12*FD_C2_fun(dx,Nx,Ngz,2,E12) + E21*FD_C2_fun(dx,Nx,Ngz,1,E22) + E22*FD_C2_fun(dx,Nx,Ngz,2,E22) &
    !         - TwoSqrt3*E12*Ahat1 - TwoSqrt3*E22*Ahat2
    !     A6 = -(6.0_dp*(Sigma_plus**2 + Sigma_minus**2 + Sigma_times**2 + Sigma2**2 + Sigma3**2) + 1.5_dp*(T_00 + T_11_down + T_22_down + T_33_down) + 3.0_dp)


    !     denom = -2.0_dp/(dx**2)*(A1 + A2) + A6

    !     ! SOR Iterative Update (Currently assumes dx=dy!)
    !     tol = 1e-10_dp
    !     iter = 0
    !     omega = 1.8_dp
    !     iter_max = 100000
    !     lapse = this%lapse ! Use lapse value from previous timestep as initial guess for the next step
    !     do while (iter < iter_max)
    !         iter = iter + 1
    !         lapse0 = lapse

    !         !### Lexicographic Sweep Ordering (i.e. just nested do loops)
    !         do j = 1,Ny
    !             do i = 1,Nx

    !                 ! 2nd Order FD
    !                 lapse(i,j) = (1.0_dp - omega)*lapse(i,j) + omega*(-A1(i,j)/(dx**2)*(lapse(i-1,j) + lapse(i+1,j)) &
    !                                 - A2(i,j)/(dy**2)*(lapse(i,j-1) + lapse(i,j+1)) &
    !                                 - A3(i,j)/(4.0_dp*dx**2)*(lapse(i-1,j-1) - lapse(i+1,j-1) - lapse(i-1,j+1) + lapse(i+1,j+1)) &
    !                                 - A4(i,j)/(2.0_dp*dx)*(-lapse(i-1,j) + lapse(i+1,j)) &
    !                                 - A5(i,j)/(2.0_dp*dy)*(-lapse(i,j-1) + lapse(i,j+1)) &
    !                                 - 3.0_dp)/denom(i,j)


    !             end do
    !         end do

    !         !### Apply BCs to new iterate
    !         ! Right Boundaries
    !         lapse(Nx+1:Nx+Ngz,:) = lapse(1:Ngz,:)
    !         lapse(:,Ny+1:Ny+Ngz) = lapse(:,1:Ngz)

    !         ! Left Boundaries
    !         lapse(1-Ngz:0,:) = lapse(Nx-Ngz+1:Nx,:)
    !         lapse(:,1-Ngz:0) = lapse(:,Ny-Ngz+1:Ny)

    !         ! Compute residual of elliptic equation every 5 iterations:
    !         if (mod(iter, 5) == 0) then
    !             do j = 1,Ny
    !                 do i = 1,Nx

    !                     res(i,j) = A1(i,j)/(dx**2)*(lapse(i-1,j) - 2.0_dp*lapse(i,j) + lapse(i+1,j)) &
    !                                 + A2(i,j)/(dy**2)*(lapse(i,j-1) - 2.0_dp*lapse(i,j) + lapse(i,j+1)) &
    !                                 + A3(i,j)/(4.0_dp*dx**2)*(lapse(i-1,j-1) - lapse(i+1,j-1) - lapse(i-1,j+1) + lapse(i+1,j+1)) &
    !                                 + A4(i,j)/(2.0_dp*dx)*(-lapse(i-1,j) + lapse(i+1,j)) &
    !                                 + A5(i,j)/(2.0_dp*dy)*(-lapse(i,j-1) + lapse(i,j+1)) &
    !                                 + A6(i,j)*lapse(i,j) + 3.0_dp

    !                 end do
    !             end do  
                
    !             ! Compute discrete L2 norm of the residual:
    !             ! res_L2 = sqrt(dx*dy*sum(res(1:Nx,1:Ny)**2))

    !             ! res = lapse(1:Nx,1:Ny) - lapse0(1:Nx,1:Ny)

    !             ! Check if max iterations reached
    !             if (maxval(abs(res)) < tol) then ! L_infinity norm, see for example "Adaptive Mesh Refinement for Coupled Elliptic-Hyperbolic Systems" by Pretorius & Choptuik 2005
    !             ! if (res_L2 < tol) then
    !                 ! print *, "Lapse converged in ", iter, " iterations"
    !                 exit
    !             end if
    !         end if


    !     end do

    !     if (iter == iter_max) then
    !         print *, "WARNING: Max iterations reached without reaching tolerance"
    !         print *, maxval(abs(res))
    !     end if

    !     ! Update system's lapse variable
    !     this%lapse = lapse


    ! end subroutine


    subroutine compute_CMC_lapse(this,t,cgrid,u,prims,lapse)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4) ! Primitive matter variables
        real(dp), intent(out) :: lapse(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        ! Frame Variables
        real(dp) :: E11(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E12(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    E13(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E21(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    E22(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E23(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    E33(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        ! Gravitational Variables
        real(dp) :: Sigma_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Sigma_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Sigma_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Sigma3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Sigma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), N_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    N_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Nhat(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Ahat1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Ahat2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    H

        ! Matter/Fluid Variables
        real(dp) :: T_00(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_01(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    T_02(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_03(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz) ! Stress-Energy components with both indices up!
        real(dp) :: mu(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu_norm(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Gamma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), pressure(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), K, n


        ! Stress-Energy Tensor Components (Indices Down!)
        real(dp) :: T_11_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz),&
                    T_22_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz),&
                    T_33_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)


        ! SOR Iteration Coefficients/Variables
        real(dp) :: A_xx(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    A_yy(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    A_xy(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    A_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    A_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    A(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    f(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    res(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)


        ! Define parameters for frequently used square roots etc.
        real(dp), parameter :: Sqrt3 = sqrt(3.0_dp), TwoSqrt3 = 2.0_dp*sqrt(3.0_dp)
        real(dp) :: dx, dy
        integer :: Nx, Ny, Ngz
        
        dx = cgrid%dx
        dy = cgrid%dy
        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz


        ! Assign solution variables
        E11 = u(:,:,1)
        E12 = u(:,:,2)
        E13 = u(:,:,3)
        E21 = u(:,:,4)
        E22 = u(:,:,5)
        E23 = u(:,:,6)
        E33 = u(:,:,7)
        Sigma_plus = u(:,:,8)
        Sigma_minus = u(:,:,9)
        Sigma_times = u(:,:,10)
        Sigma2 = u(:,:,11)
        Sigma3 = u(:,:,12)
        Ahat1 = u(:,:,13)
        Ahat2 = u(:,:,14)
        Nhat = u(:,:,15)
        N_plus = u(:,:,16)
        N_times = u(:,:,17)
        T_00 = u(:,:,18)
        T_01 = u(:,:,19)
        T_02 = u(:,:,20)
        T_03 = u(:,:,21)
        mu = prims(:,:,1)
        nu1 = prims(:,:,2)
        nu2 = prims(:,:,3)
        nu3 = prims(:,:,4)

        ! Auxiliary Fluid Variables
        nu_norm = nu1**2 + nu2**2 + nu3**2
        Gamma2 = 1.0_dp/(1.0_dp - nu_norm)
        K = this%K
        n = this%n
        H = this%H
        pressure = K*(3*H**2)**(1/n)*mu**((n + 1.0_dp)/n)
        

        ! ! Compute *Total* Stress-Energy Tensor Components (Both indices down!)
        T_11_down = Gamma2*(mu + pressure)*nu1**2 + pressure
        T_22_down = Gamma2*(mu + pressure)*nu2**2 + pressure
        T_33_down = Gamma2*(mu + pressure)*nu3**2 + pressure

        ! Stress-Energy Components for Vacuum
        ! T_11_down = 0.0_dp
        ! T_22_down = 0.0_dp
        ! T_33_down = 0.0_dp

        


        ! Compute Iteration Coefficients
        A_xx = E11**2 + E21**2
        A_yy = E12**2 + E22**2
        A_xy = 2.0_dp*(E11*E12 + E21*E22)
        A_x = E11*FD_C2_fun(dx,Nx,Ngz,1,E11) + E12*FD_C2_fun(dx,Nx,Ngz,2,E11) + E21*FD_C2_fun(dx,Nx,Ngz,1,E21) + E22*FD_C2_fun(dx,Nx,Ngz,2,E21) &
            - TwoSqrt3*E11*Ahat1 - TwoSqrt3*E21*Ahat2
        A_y = E11*FD_C2_fun(dx,Nx,Ngz,1,E12) + E12*FD_C2_fun(dx,Nx,Ngz,2,E12) + E21*FD_C2_fun(dx,Nx,Ngz,1,E22) + E22*FD_C2_fun(dx,Nx,Ngz,2,E22) &
            - TwoSqrt3*E12*Ahat1 - TwoSqrt3*E22*Ahat2
        A = -(6.0_dp*(Sigma_plus**2 + Sigma_minus**2 + Sigma_times**2 + Sigma2**2 + Sigma3**2) + 1.5_dp*(T_00 + T_11_down + T_22_down + T_33_down) + 3.0_dp)
        f = -3.0_dp


        ! Hamiltonian Constraint Modified Coefficients
        ! A_xx = E11**2 + E21**2
        ! A_yy = E12**2 + E22**2
        ! A_xy = 2.0_dp*(E11*E12 + E21*E22)
        ! A_x = E11*FD_C2_fun(dx,Nx,Ngz,1,E11) + E12*FD_C2_fun(dx,Nx,Ngz,2,E11) + E21*FD_C2_fun(dx,Nx,Ngz,1,E21) + E22*FD_C2_fun(dx,Nx,Ngz,2,E21) &
        !     - TwoSqrt3*E11*Ahat1 - TwoSqrt3*E21*Ahat2
        ! A_y = E11*FD_C2_fun(dx,Nx,Ngz,1,E12) + E12*FD_C2_fun(dx,Nx,Ngz,2,E12) + E21*FD_C2_fun(dx,Nx,Ngz,1,E22) + E22*FD_C2_fun(dx,Nx,Ngz,2,E22) &
        !     - TwoSqrt3*E12*Ahat1 - TwoSqrt3*E22*Ahat2
        ! A = -( -Sqrt3*(E11*FD_C2_fun(dx,Nx,Ngz,1,Ahat1) + E12*FD_C2_fun(dx,Nx,Ngz,2,Ahat1)) - Sqrt3*(E21*FD_C2_fun(dx,Nx,Ngz,1,Ahat2) + E22*FD_C2_fun(dx,Nx,Ngz,2,Ahat2)) &
        !     + 7.5_dp*(Sigma_plus**2 + Sigma_minus**2 + Sigma_times**2 + Sigma2**2 + Sigma3**2) + 1.5_dp*(Nhat**2 + N_times**2 + N_plus**2) &
        !     + 4.5_dp*(Ahat1**2 + Ahat2**2) + (3.0_dp*T_00 + 1.5_dp*(T_11_down + T_22_down + T_33_down)) + 3.0_dp/2.0_dp)
        ! f = -3.0_dp

        ! A_xx = 1.0_dp
        ! A_yy = 1.0_dp
        ! A_xy = 0.0_dp
        ! A_x = 0.0_dp
        ! A_y = 0.0_dp
        ! A = -1.0_dp

        ! lapse = 1.0_dp
        lapse = this%lapse
        call full_multigrid(Nx,Ny,dx,dy,4,A_xx,A_yy,A_xy,A_x,A_y,A,f,1,lapse,res)

        ! Update system's lapse variable
        this%lapse = lapse


    end subroutine



    !########################################################
    !# Compute Characteristic Speeds
    !########################################################

    ! Characteristic speeds along xi coordinate direction
    subroutine compute_characteristic_speeds_x1(this,cgrid,t,grav_plus_x,grav_minus_x,prims_plus_x,prims_minus_x,char_speed_x)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: grav_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5), grav_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5)
        real(dp), intent(in) :: prims_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), prims_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp), intent(out) :: char_speed_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: char_speed_x_total(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: mu_plus, mu_minus, nu1_plus, nu1_minus, &
                     nu2_plus, nu2_minus, nu3_plus, nu3_minus, H
        real(dp) :: nu_norm_plus, nu_norm_minus, Gamma2_plus, Gamma2_minus
        real(dp) :: alpha_plus, E11_plus, E12_plus, E21_plus, E22_plus
        real(dp) :: alpha_minus, E11_minus, E12_minus, E21_minus, E22_minus
        real(dp) :: cs2_plus, cs2_minus
        real(dp) :: lam1_plus, lam2_plus, lam3_plus, lam4_plus, lam1_minus, lam2_minus, lam3_minus, lam4_minus
        integer :: i, j, Nx, Ny, Ngz


        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        H = this%H
        

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                mu_plus = prims_plus_x(i,j,1)
                nu1_plus = prims_plus_x(i,j,2)
                nu2_plus = prims_plus_x(i,j,3)
                nu3_plus = prims_plus_x(i,j,4)
                nu_norm_plus = nu1_plus**2 + nu2_plus**2 + nu3_plus**2
                Gamma2_plus = 1.0_dp/(1.0_dp - nu_norm_plus)
                alpha_plus = grav_plus_x(i,j,1)
                E11_plus = grav_plus_x(i,j,2)
                E12_plus = grav_plus_x(i,j,3)
                E21_plus = grav_plus_x(i,j,4)
                E22_plus = grav_plus_x(i,j,5)
                cs2_plus = (this%n + 1.0_dp)/(this%n)*(3.0_dp*H**2)**(1/this%n)*this%K*mu_plus**(1/this%n)
                

                mu_minus = prims_minus_x(i,j,1)
                nu1_minus = prims_minus_x(i,j,2)
                nu2_minus = prims_minus_x(i,j,3)
                nu3_minus = prims_minus_x(i,j,4)
                nu_norm_minus = nu1_minus**2 + nu2_minus**2 + nu3_minus**2
                Gamma2_minus = 1.0_dp/(1.0_dp - nu_norm_minus)
                alpha_minus = grav_minus_x(i,j,1)
                E11_minus = grav_minus_x(i,j,2)
                E12_minus = grav_minus_x(i,j,3)
                E21_minus = grav_minus_x(i,j,4)
                E22_minus = grav_minus_x(i,j,5)
                cs2_minus = (this%n + 1.0_dp)/(this%n)*(3.0_dp*H**2)**(1/this%n)*this%K*mu_minus**(1/this%n)

                ! Euler lambda 1
                lam1_plus = alpha_plus*(E11_plus*nu1_plus + E21_plus*nu2_plus) ! Euler lambda 1

                ! Euler lambda 2
                lam2_plus = alpha_plus/(-1.0_dp + nu_norm_plus*cs2_plus)*((E11_plus*nu1_plus + E21_plus*nu2_plus)*(cs2_plus - 1.0_dp) &
                        + sqrt((nu_norm_plus - 1.0_dp)*cs2_plus*((E11_plus)**2*(-1.0_dp + cs2_plus*nu_norm_plus - (cs2_plus-1.0_dp)*nu1_plus**2)&
                        + (E21_plus)**2*(-1.0_dp + cs2_plus*nu_norm_plus - (cs2_plus-1.0_dp)*nu2_plus**2) - 2.0_dp*E11_plus*E21_plus*(cs2_plus-1.0_dp)*nu1_plus*nu2_plus)))

                ! Euler lambda 3
                lam3_plus =  alpha_plus/(-1.0_dp + nu_norm_plus*cs2_plus)*((E11_plus*nu1_plus + E21_plus*nu2_plus)*(cs2_plus - 1.0_dp) &
                        - sqrt((nu_norm_plus - 1.0_dp)*cs2_plus*((E11_plus)**2*(-1.0_dp + cs2_plus*nu_norm_plus - (cs2_plus-1.0_dp)*nu1_plus**2)&
                        + (E21_plus)**2*(-1.0_dp + cs2_plus*nu_norm_plus - (cs2_plus-1.0_dp)*nu2_plus**2) - 2.0_dp*E11_plus*E21_plus*(cs2_plus-1.0_dp)*nu1_plus*nu2_plus))) ! Euler lambda 3

                ! Largest Gravitational Characteristic Speed
                lam4_plus = alpha_plus*sqrt(E11_plus**2 + E21_plus**2) 


                ! Euler lambda 1
                lam1_minus = alpha_minus*(E11_minus*nu1_minus + E21_minus*nu2_minus) 

                ! Euler lambda 2
                lam2_minus =  alpha_minus/(-1.0_dp + nu_norm_minus*cs2_minus)*((E11_minus*nu1_minus + E21_minus*nu2_minus)*(cs2_minus - 1.0_dp) &
                        + sqrt((nu_norm_minus - 1.0_dp)*cs2_minus*((E11_minus)**2*(-1.0_dp + cs2_minus*nu_norm_minus - (cs2_minus-1.0_dp)*nu1_minus**2)&
                        + (E21_minus)**2*(-1.0_dp + cs2_minus*nu_norm_minus - (cs2_minus-1.0_dp)*nu2_minus**2) - 2.0_dp*E11_minus*E21_minus*(cs2_minus-1.0_dp)*nu1_minus*nu2_minus))) 

                ! Euler lambda 3
                lam3_minus =  alpha_minus/(-1.0_dp + nu_norm_minus*cs2_minus)*((E11_minus*nu1_minus + E21_minus*nu2_minus)*(cs2_minus - 1.0_dp) &
                        - sqrt((nu_norm_minus - 1.0_dp)*cs2_minus*((E11_minus)**2*(-1.0_dp + cs2_minus*nu_norm_minus - (cs2_minus-1.0_dp)*nu1_minus**2)&
                        + (E21_minus)**2*(-1.0_dp + cs2_minus*nu_norm_minus - (cs2_minus-1.0_dp)*nu2_minus**2) - 2.0_dp*E11_minus*E21_minus*(cs2_minus-1.0_dp)*nu1_minus*nu2_minus))) 

                ! Largest Gravitational Characteristic Speed
                lam4_minus = alpha_minus*sqrt(E11_minus**2 + E21_minus**2) 
                   
                ! ! Compute the largest value of the characteristic speeds at each cell
                char_speed_x(i,j) = max(abs(lam1_plus), abs(lam2_plus), abs(lam3_plus),&
                                        abs(lam1_minus), abs(lam2_minus), abs(lam3_minus))

                char_speed_x_total(i,j) = max(abs(lam1_plus), abs(lam2_plus), abs(lam3_plus), abs(lam4_plus),&
                                            abs(lam1_minus), abs(lam2_minus), abs(lam3_minus), abs(lam4_minus))


                ! char_speed_x_total(i,j) = max(abs(lam4_plus), abs(lam4_minus)) ! For vacuum



            end do
        end do

         ! Compute the largest value of the characteristic speeds over the *entire* domain
        this%CS_x = maxval(char_speed_x_total(0:Nx,1:Ny))
        this%CS_x = max(this%CS_x, 1.0e-12_dp) ! Make sure CS_x doesn't return zero

        ! print *, "CS_x = ", this%CS_x


    end subroutine compute_characteristic_speeds_x1


    subroutine compute_characteristic_speeds_x2(this,cgrid,t,grav_plus_y,grav_minus_y,prims_plus_y, prims_minus_y,char_speed_y)
        implicit none
        class(einstein_euler), intent(inout) :: this
        real(dp), intent(in) :: t
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: grav_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5), grav_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5)
        real(dp), intent(in) :: prims_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), prims_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp), intent(out) :: char_speed_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: char_speed_y_total(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: mu_plus, mu_minus, nu1_plus, nu1_minus, &
                     nu2_plus, nu2_minus, nu3_plus, nu3_minus, H
        real(dp) :: nu_norm_plus, nu_norm_minus, Gamma2_plus, Gamma2_minus
        real(dp) :: alpha_plus, E11_plus, E12_plus, E21_plus, E22_plus
        real(dp) :: alpha_minus, E11_minus, E12_minus, E21_minus, E22_minus
        real(dp) :: cs2_plus, cs2_minus
        real(dp) :: lam1_plus, lam2_plus, lam3_plus, lam4_plus, lam1_minus, lam2_minus, lam3_minus, lam4_minus
        integer :: i, j, Nx, Ny, Ngz


        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        H = this%H
        

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                mu_plus = prims_plus_y(i,j,1)
                nu1_plus = prims_plus_y(i,j,2)
                nu2_plus = prims_plus_y(i,j,3)
                nu3_plus = prims_plus_y(i,j,4)
                nu_norm_plus = nu1_plus**2 + nu2_plus**2 + nu3_plus**2
                Gamma2_plus = 1.0_dp/(1.0_dp - nu_norm_plus)
                alpha_plus = grav_plus_y(i,j,1)
                E11_plus = grav_plus_y(i,j,2)
                E12_plus = grav_plus_y(i,j,3)
                E21_plus = grav_plus_y(i,j,4)
                E22_plus = grav_plus_y(i,j,5)
                cs2_plus = (this%n + 1.0_dp)/(this%n)*(3.0_dp*H**2)**(1/this%n)*this%K*mu_plus**(1/this%n)
                

                mu_minus = prims_minus_y(i,j,1)
                nu1_minus = prims_minus_y(i,j,2)
                nu2_minus = prims_minus_y(i,j,3)
                nu3_minus = prims_minus_y(i,j,4)
                nu_norm_minus = nu1_minus**2 + nu2_minus**2 + nu3_minus**2
                Gamma2_minus = 1.0_dp/(1.0_dp - nu_norm_minus)
                alpha_minus = grav_minus_y(i,j,1)
                E11_minus = grav_minus_y(i,j,2)
                E12_minus = grav_minus_y(i,j,3)
                E21_minus = grav_minus_y(i,j,4)
                E22_minus = grav_minus_y(i,j,5)
                cs2_minus = (this%n + 1.0_dp)/(this%n)*(3.0_dp*H**2)**(1/this%n)*this%K*mu_minus**(1/this%n)

                ! Euler lambda 1
                lam1_plus = alpha_plus*(E12_plus*nu1_plus + E22_plus*nu2_plus) ! Euler lambda 1

                ! Euler lambda 2
                lam2_plus = alpha_plus/(-1.0_dp + nu_norm_plus*cs2_plus)*((E12_plus*nu1_plus + E22_plus*nu2_plus)*(cs2_plus - 1.0_dp) &
                        + sqrt((nu_norm_plus - 1.0_dp)*cs2_plus*((E12_plus)**2*(-1.0_dp + cs2_plus*nu_norm_plus - (cs2_plus-1.0_dp)*nu1_plus**2)&
                        + (E22_plus)**2*(-1.0_dp + cs2_plus*nu_norm_plus - (cs2_plus-1.0_dp)*nu2_plus**2) - 2.0_dp*E12_plus*E22_plus*(cs2_plus-1.0_dp)*nu1_plus*nu2_plus)))

                ! Euler lambda 3
                lam3_plus =  alpha_plus/(-1.0_dp + nu_norm_plus*cs2_plus)*((E12_plus*nu1_plus + E22_plus*nu2_plus)*(cs2_plus - 1.0_dp) &
                        - sqrt((nu_norm_plus - 1.0_dp)*cs2_plus*((E12_plus)**2*(-1.0_dp + cs2_plus*nu_norm_plus - (cs2_plus-1.0_dp)*nu1_plus**2)&
                        + (E22_plus)**2*(-1.0_dp + cs2_plus*nu_norm_plus - (cs2_plus-1.0_dp)*nu2_plus**2) - 2.0_dp*E12_plus*E22_plus*(cs2_plus-1.0_dp)*nu1_plus*nu2_plus))) ! Euler lambda 3

                ! Gravitational Characteristic Speeds
                lam4_plus = alpha_plus*sqrt(E12_plus**2 + E22_plus**2) 


                ! Euler lambda 1
                lam1_minus = alpha_minus*(E12_minus*nu1_minus + E22_minus*nu2_minus) 

                ! Euler lambda 2
                lam2_minus =  alpha_minus/(-1.0_dp + nu_norm_minus*cs2_minus)*((E12_minus*nu1_minus + E22_minus*nu2_minus)*(cs2_minus - 1.0_dp) &
                        + sqrt((nu_norm_minus - 1.0_dp)*cs2_minus*((E12_minus)**2*(-1.0_dp + cs2_minus*nu_norm_minus - (cs2_minus-1.0_dp)*nu1_minus**2)&
                        + (E22_minus)**2*(-1.0_dp + cs2_minus*nu_norm_minus - (cs2_minus-1.0_dp)*nu2_minus**2) - 2.0_dp*E12_minus*E22_minus*(cs2_minus-1.0_dp)*nu1_minus*nu2_minus))) 

                ! Euler lambda 3
                lam3_minus =  alpha_minus/(-1.0_dp + nu_norm_minus*cs2_minus)*((E12_minus*nu1_minus + E22_minus*nu2_minus)*(cs2_minus - 1.0_dp) &
                        - sqrt((nu_norm_minus - 1.0_dp)*cs2_minus*((E12_minus)**2*(-1.0_dp + cs2_minus*nu_norm_minus - (cs2_minus-1.0_dp)*nu1_minus**2)&
                        + (E22_minus)**2*(-1.0_dp + cs2_minus*nu_norm_minus - (cs2_minus-1.0_dp)*nu2_minus**2) - 2.0_dp*E12_minus*E22_minus*(cs2_minus-1.0_dp)*nu1_minus*nu2_minus))) 

                ! Gravitational Characteristic Speeds
                lam4_minus = alpha_minus*sqrt(E12_minus**2 + E22_minus**2) 
                   
                ! ! Compute the largest value of the characteristic speeds at each cell
                char_speed_y(i,j) = max(abs(lam1_plus), abs(lam2_plus), abs(lam3_plus),&
                                        abs(lam1_minus), abs(lam2_minus), abs(lam3_minus))

                char_speed_y_total(i,j) = max(abs(lam1_plus), abs(lam2_plus), abs(lam3_plus), abs(lam4_plus),&
                                            abs(lam1_minus), abs(lam2_minus), abs(lam3_minus), abs(lam4_minus))


                ! char_speed_y_total(i,j) = max(abs(lam4_plus), abs(lam4_minus)) ! For vacuum



            end do
        end do
                
        ! Compute the largest value of the characteristic speeds over the *entire* domain
        this%CS_y = maxval(char_speed_y_total(1:Nx,0:Ny))
        this%CS_y = max(this%CS_y, 1.0e-12_dp) ! Make sure CS_y doesn't return zero

        ! print *, "CS_y = ", this%CS_y
    

    end subroutine compute_characteristic_speeds_x2

    !########################################################
    !# Compute Fluid Fluxes
    !########################################################

     subroutine compute_fluid_flux_F1(this,cgrid,t,grav_plus_x,grav_minus_x,prims_plus_x,prims_minus_x,flux_F1_plus, flux_F1_minus)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: grav_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5), grav_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5)
        real(dp), intent(in) :: prims_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), prims_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp), intent(out) :: flux_F1_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), flux_F1_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: mu_plus, mu_minus, nu1_plus, nu1_minus, &
                     nu2_plus, nu2_minus, nu3_plus, nu3_minus, H
        real(dp) :: nu_norm_plus, nu_norm_minus, Gamma2_plus, Gamma2_minus
        real(dp) :: alpha_plus, E11_plus, E12_plus, E21_plus, E22_plus
        real(dp) :: alpha_minus, E11_minus, E12_minus, E21_minus, E22_minus
        real(dp) :: pressure_plus, pressure_minus
        real(dp) :: T_01_plus, T_02_plus, T_11_plus, T_12_plus, T_13_plus, T_22_plus, T_23_plus
        real(dp) :: T_01_minus, T_02_minus, T_11_minus, T_12_minus, T_13_minus, T_22_minus, T_23_minus
        integer :: i, j, Nx, Ny, Ngz

        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        H = this%H

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz


                mu_plus = prims_plus_x(i,j,1)
                nu1_plus = prims_plus_x(i,j,2)
                nu2_plus = prims_plus_x(i,j,3)
                nu3_plus = prims_plus_x(i,j,4)
                nu_norm_plus = nu1_plus**2 + nu2_plus**2 + nu3_plus**2
                Gamma2_plus = 1.0_dp/(1.0_dp - nu_norm_plus)
                pressure_plus = this%K*(3.0_dp*H**2)**(1/this%n)*mu_plus**((this%n+1.0_dp)/(this%n))
                alpha_plus = grav_plus_x(i,j,1)
                E11_plus = grav_plus_x(i,j,2)
                E12_plus = grav_plus_x(i,j,3)
                E21_plus = grav_plus_x(i,j,4)
                E22_plus = grav_plus_x(i,j,5)
                

                mu_minus = prims_minus_x(i,j,1)
                nu1_minus = prims_minus_x(i,j,2)
                nu2_minus = prims_minus_x(i,j,3)
                nu3_minus = prims_minus_x(i,j,4)
                nu_norm_minus = nu1_minus**2 + nu2_minus**2 + nu3_minus**2
                Gamma2_minus = 1.0_dp/(1.0_dp - nu_norm_minus)
                pressure_minus = this%K*(3.0_dp*H**2)**(1/this%n)*mu_minus**((this%n+1.0_dp)/(this%n))
                alpha_minus = grav_minus_x(i,j,1)
                E11_minus = grav_minus_x(i,j,2)
                E12_minus = grav_minus_x(i,j,3)
                E21_minus = grav_minus_x(i,j,4)
                E22_minus = grav_minus_x(i,j,5)
                


                T_01_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu1_plus
                T_02_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu2_plus
                T_11_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu1_plus**2 + pressure_plus
                T_12_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu1_plus*nu2_plus
                T_13_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu1_plus*nu3_plus
                T_22_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu2_plus**2 + pressure_plus
                T_23_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu2_plus*nu3_plus

                T_01_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu1_minus
                T_02_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu2_minus
                T_11_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu1_minus**2 + pressure_minus
                T_12_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu1_minus*nu2_minus
                T_13_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu1_minus*nu3_minus
                T_22_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu2_minus**2 + pressure_minus
                T_23_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu2_minus*nu3_minus


                ! Compute fluxes
                flux_F1_plus(i,j,1) = alpha_plus*(E11_plus*T_01_plus + E21_plus*T_02_plus)
                flux_F1_minus(i,j,1) = alpha_minus*(E11_minus*T_01_minus + E21_minus*T_02_minus)

                flux_F1_plus(i,j,2) = alpha_plus*(E11_plus*T_11_plus + E21_plus*T_12_plus)
                flux_F1_minus(i,j,2) = alpha_minus*(E11_minus*T_11_minus + E21_minus*T_12_minus)

                flux_F1_plus(i,j,3) = alpha_plus*(E11_plus*T_12_plus + E21_plus*T_22_plus)
                flux_F1_minus(i,j,3) = alpha_minus*(E11_minus*T_12_minus + E21_minus*T_22_minus)

                flux_F1_plus(i,j,4) = alpha_plus*(E11_plus*T_13_plus + E21_plus*T_23_plus)
                flux_F1_minus(i,j,4) = alpha_minus*(E11_minus*T_13_minus + E21_minus*T_23_minus)

            end do
        end do

        

    end subroutine compute_fluid_flux_F1


    subroutine compute_fluid_flux_F2(this,cgrid,t,grav_plus_y,grav_minus_y,prims_plus_y,prims_minus_y,flux_F2_plus, flux_F2_minus)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: grav_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5), grav_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5)
        real(dp), intent(in) :: prims_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), prims_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp), intent(out) :: flux_F2_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), flux_F2_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: mu_plus, mu_minus, nu1_plus, nu1_minus, &
                     nu2_plus, nu2_minus, nu3_plus, nu3_minus, H
        real(dp) :: nu_norm_plus, nu_norm_minus, Gamma2_plus, Gamma2_minus
        real(dp) :: alpha_plus, E11_plus, E12_plus, E21_plus, E22_plus
        real(dp) :: alpha_minus, E11_minus, E12_minus, E21_minus, E22_minus
        real(dp) :: pressure_plus, pressure_minus
        real(dp) :: T_01_plus, T_02_plus, T_11_plus, T_12_plus, T_13_plus, T_22_plus, T_23_plus
        real(dp) :: T_01_minus, T_02_minus, T_11_minus, T_12_minus, T_13_minus, T_22_minus, T_23_minus
        integer :: i, j, Nx, Ny, Ngz


        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        H = this%H
        

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz


                mu_plus = prims_plus_y(i,j,1)
                nu1_plus = prims_plus_y(i,j,2)
                nu2_plus = prims_plus_y(i,j,3)
                nu3_plus = prims_plus_y(i,j,4)
                nu_norm_plus = nu1_plus**2 + nu2_plus**2 + nu3_plus**2
                Gamma2_plus = 1.0_dp/(1.0_dp - nu_norm_plus)
                pressure_plus = this%K*(3.0_dp*H**2)**(1/this%n)*mu_plus**((this%n+1.0_dp)/(this%n))
                alpha_plus = grav_plus_y(i,j,1)
                E11_plus = grav_plus_y(i,j,2)
                E12_plus = grav_plus_y(i,j,3)
                E21_plus = grav_plus_y(i,j,4)
                E22_plus = grav_plus_y(i,j,5)
                

                mu_minus = prims_minus_y(i,j,1)
                nu1_minus = prims_minus_y(i,j,2)
                nu2_minus = prims_minus_y(i,j,3)
                nu3_minus = prims_minus_y(i,j,4)
                nu_norm_minus = nu1_minus**2 + nu2_minus**2 + nu3_minus**2
                Gamma2_minus = 1.0_dp/(1.0_dp - nu_norm_minus)
                alpha_minus = grav_minus_y(i,j,1)
                E11_minus = grav_minus_y(i,j,2)
                E12_minus = grav_minus_y(i,j,3)
                E21_minus = grav_minus_y(i,j,4)
                E22_minus = grav_minus_y(i,j,5)
                pressure_minus = this%K*(3.0_dp*H**2)**(1/this%n)*mu_minus**((this%n+1.0_dp)/(this%n))


                T_01_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu1_plus
                T_02_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu2_plus
                T_11_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu1_plus**2 + pressure_plus
                T_12_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu1_plus*nu2_plus
                T_13_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu1_plus*nu3_plus
                T_22_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu2_plus**2 + pressure_plus
                T_23_plus = Gamma2_plus*(mu_plus + pressure_plus)*nu2_plus*nu3_plus

                T_01_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu1_minus
                T_02_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu2_minus
                T_11_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu1_minus**2 + pressure_minus
                T_12_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu1_minus*nu2_minus
                T_13_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu1_minus*nu3_minus
                T_22_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu2_minus**2 + pressure_minus
                T_23_minus = Gamma2_minus*(mu_minus + pressure_minus)*nu2_minus*nu3_minus


                ! Compute fluxes
                flux_F2_plus(i,j,1) = alpha_plus*(E12_plus*T_01_plus + E22_plus*T_02_plus)
                flux_F2_minus(i,j,1) = alpha_minus*(E12_minus*T_01_minus + E22_minus*T_02_minus)

                flux_F2_plus(i,j,2) = alpha_plus*(E12_plus*T_11_plus + E22_plus*T_12_plus)
                flux_F2_minus(i,j,2) = alpha_minus*(E12_minus*T_11_minus + E22_minus*T_12_minus)

                flux_F2_plus(i,j,3) = alpha_plus*(E12_plus*T_12_plus + E22_plus*T_22_plus)
                flux_F2_minus(i,j,3) = alpha_minus*(E12_minus*T_12_minus + E22_minus*T_22_minus)

                flux_F2_plus(i,j,4) = alpha_plus*(E12_plus*T_13_plus + E22_plus*T_23_plus)
                flux_F2_minus(i,j,4) = alpha_minus*(E12_minus*T_13_minus + E22_minus*T_23_minus)

            end do
        end do

    end subroutine compute_fluid_flux_F2




    !########################################################
    !# Compute Sources
    !########################################################

    subroutine compute_sources(this,t,cgrid,u,prims,sources)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4) ! Primitive matter variables
        real(dp), intent(out) :: sources(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)

        ! Frame Variables
        real(dp) :: E11(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E12(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    E13(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E21(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    E22(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E23(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    E33(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        ! Gravitational Variables
        real(dp) :: Sigma_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Sigma_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Sigma_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Sigma3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Sigma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), N_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    N_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Nhat(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Ahat1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Ahat2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    q(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    C_H(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        ! Matter/Fluid Variables
        real(dp) :: T_00(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_01(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_02(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_03(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), & ! Stress-Energy components with both indices up!
                    T_11(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_12(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_13(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_22(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    T_23(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_33(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz) 

        real(dp) :: mu(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu_norm(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Gamma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), pressure(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), K, n


        ! Stress-Energy Tensor Components (Indices Down!)
        real(dp) :: T_00_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_01_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_02_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz),&
                    T_03_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_11_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_12_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz),&
                    T_13_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_22_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_23_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz),&
                    T_33_down(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)


        ! Gauge Variables
        real(dp) :: alpha(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    R3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    udot1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    udot2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    alpha0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    kappa, tau, dttau, delta_1, delta_2

        ! Define parameters for frequently used square roots etc.
        real(dp), parameter :: Sqrt3 = sqrt(3.0_dp), TwoSqrt3 = 2.0_dp*sqrt(3.0_dp)
        real(dp) :: dx, dy
        integer :: Nx, Ny, Ngz
        
        dx = cgrid%dx
        dy = cgrid%dy
        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz


        ! Assign solution variables
        E11 = u(:,:,1)
        E12 = u(:,:,2)
        E13 = u(:,:,3)
        E21 = u(:,:,4)
        E22 = u(:,:,5)
        E23 = u(:,:,6)
        E33 = u(:,:,7)
        Sigma_plus = u(:,:,8)
        Sigma_minus = u(:,:,9)
        Sigma_times = u(:,:,10)
        Sigma2 = u(:,:,11)
        Sigma3 = u(:,:,12)
        Ahat1 = u(:,:,13)
        Ahat2 = u(:,:,14)
        Nhat = u(:,:,15)
        N_plus = u(:,:,16)
        N_times = u(:,:,17)
        T_00 = u(:,:,18)
        T_01 = u(:,:,19)
        T_02 = u(:,:,20)
        T_03 = u(:,:,21)
        mu = prims(:,:,1)
        nu1 = prims(:,:,2)
        nu2 = prims(:,:,3)
        nu3 = prims(:,:,4)


        ! Compute Hamiltonian Constraint:
        C_H = 2.0_dp/Sqrt3*(E11*FD_C2_fun(dx,Nx,Ngz,1,Ahat1) + E12*FD_C2_fun(dx,Nx,Ngz,2,Ahat1) + E21*FD_C2_fun(dx,Nx,Ngz,1,Ahat2) + E22*FD_C2_fun(dx,Nx,Ngz,2,Ahat2))&
                    + 1.0_dp - 4.0_dp*(Ahat1**2 + Ahat2**2) &
                    - 1.0_dp*(Nhat**2 + N_times**2 + N_plus**2) - 1.0_dp*(Sigma_plus**2 + Sigma_minus**2 + Sigma2**2 + Sigma3**2 + Sigma_times**2) &
                    - 1.0_dp*T_00


        !#---------------------------------------
        !# Gauge Quantities for CMC Slicing
        !#---------------------------------------
        R3 = 0.0_dp 
        ! R3 = -sqrt(3.0_dp)*Sigma3
        ! alpha = 1.0_dp
        ! udot1 = 0.0_dp
        ! udot2 = 0.0_dp
        alpha = this%lapse
        udot1(1:Nx,1:Ny) = alpha(1:Nx,1:Ny)**(-1)*e1(alpha) ! e1 function only applies to interior point!
        udot2(1:Nx,1:Ny) = alpha(1:Nx,1:Ny)**(-1)*e2(alpha)

        ! Update Boundaries
        udot1(Nx+1:Nx+Ngz,:) = udot1(1:Ngz,:)
        udot1(:,Ny+1:Ny+Ngz) = udot1(:,1:Ngz)
        udot1(1-Ngz:0,:)     = udot1(Nx-Ngz+1:Nx,:)
        udot1(:,1-Ngz:0)     = udot1(:,Ny-Ngz+1:Ny)

        udot2(Nx+1:Nx+Ngz,:) = udot2(1:Ngz,:)
        udot2(:,Ny+1:Ny+Ngz) = udot2(:,1:Ngz)
        udot2(1-Ngz:0,:)     = udot2(Nx-Ngz+1:Nx,:)
        udot2(:,1-Ngz:0)     = udot2(:,Ny-Ngz+1:Ny)

        !----------------------------------------

        ! Auxiliary Fluid Variables
        nu_norm = nu1**2 + nu2**2 + nu3**2
        Gamma2 = 1.0_dp/(1.0_dp - nu_norm)
        K = this%K
        n = this%n
        pressure = K*(3.0_dp*this%H**2)**(1/n)*mu**((n + 1.0_dp)/n)
        

        ! ! Compute *Total* Stress-Energy Tensor Components (Both indices down!)
        T_00_down = T_00
        T_01_down = -T_01
        T_02_down = -T_02
        T_03_down = -T_03
        T_11_down = Gamma2*(mu + pressure)*nu1**2 + pressure
        T_12_down = Gamma2*(mu + pressure)*nu1*nu2
        T_13_down = Gamma2*(mu + pressure)*nu1*nu3
        T_22_down = Gamma2*(mu + pressure)*nu2**2 + pressure
        T_23_down = Gamma2*(mu + pressure)*nu2*nu3
        T_33_down = Gamma2*(mu + pressure)*nu3**2 + pressure

        T_11 = T_11_down
        T_12 = T_12_down
        T_13 = T_13_down
        T_22 = T_22_down
        T_23 = T_23_down
        T_33 = T_33_down

        ! Stress-Energy Components with *only* cosmological constant term
        ! T_00 = lmbda
        ! T_01 = 0.0_dp
        ! T_02 = 0.0_dp
        ! T_03 = 0.0_dp
        ! T_11 = -lmbda
        ! T_12 = 0.0_dp
        ! T_13 = 0.0_dp
        ! T_22 = -lmbda
        ! T_23 = 0.0_dp
        ! T_33 = -lmbda


        ! Stress-Energy Components for Vacuum
        ! T_00_down = 0.0_dp
        ! T_01_down = 0.0_dp
        ! T_02_down = 0.0_dp
        ! T_03_down = 0.0_dp
        ! T_11_down = 0.0_dp
        ! T_12_down = 0.0_dp
        ! T_13_down = 0.0_dp
        ! T_22_down = 0.0_dp
        ! T_23_down = 0.0_dp
        ! T_33_down = 0.0_dp


        ! NB: q := -1.0_dp/tau*alpha**(-1)*dttau - 1.0_dp for CMC slicing
        q = alpha**(-1) - 1.0_dp !
        ! q = 0.0_dp
        ! q(1:Nx,1:Ny) = -1.0_dp/3.0_dp*(e1(udot1) + e2(udot2)) - 1.0_dp/3.0_dp*udot1(1:Nx,1:Ny)*(udot1(1:Nx,1:Ny) - 2.0_dp*sqrt(3.0_dp)*Ahat1(1:Nx,1:Ny)) &
        !                 - 1.0_dp/3.0_dp*udot2(1:Nx,1:Ny)*(udot2(1:Nx,1:Ny) - 2.0_dp*sqrt(3.0_dp)*Ahat2(1:Nx,1:Ny)) &
        !                 +2.0_dp*(Sigma_plus(1:Nx,1:Ny)**2 + Sigma_minus(1:Nx,1:Ny)**2 + Sigma2(1:Nx,1:Ny)**2 + Sigma3(1:Nx,1:Ny)**2 + Sigma_times(1:Nx,1:Ny)**2) &
        !                 + 0.5_dp*(T_00(1:Nx,1:Ny) + T_11_down(1:Nx,1:Ny) + T_22_down(1:Nx,1:Ny) + T_33_down(1:Nx,1:Ny))


        !---------------- Frame Coordinate Components -------------!

        sources(:,:,1) = (q + 1.0_dp)*E11 - (1.0_dp - 2.0_dp*Sigma_plus)*E11 - (Sqrt3*Sigma3 + R3)*E21

        sources(:,:,2) = (q + 1.0_dp)*E12  - (1.0_dp - 2.0_dp*Sigma_plus)*E12 - (Sqrt3*Sigma3 + R3)*E22

        sources(:,:,3) = (q + 1.0_dp)*E13 - (1.0_dp - 2.0_dp*Sigma_plus)*E13 - (Sqrt3*Sigma3 + R3)*E23 - TwoSqrt3*Sigma2*E33

        sources(:,:,4) = (q + 1.0_dp)*E21  - (Sqrt3*Sigma3 - R3)*E11 - (1.0_dp + Sigma_plus + Sqrt3*Sigma_minus)*E21

        sources(:,:,5) = (q + 1.0_dp)*E22  - (Sqrt3*Sigma3 - R3)*E12 - (1.0_dp + Sigma_plus + Sqrt3*Sigma_minus)*E22

        sources(:,:,6) = (q + 1.0_dp)*E23  - (Sqrt3*Sigma3 - R3)*E13 - (1.0_dp + Sigma_plus + Sqrt3*Sigma_minus)*E23 - TwoSqrt3*Sigma_times*E33

        sources(:,:,7) = (q + 1.0_dp)*E33  - (1.0_dp + Sigma_plus - Sqrt3*Sigma_minus)*E33


        !---------------- Gravitational Variables -----------------!

        sources(:,:,8) = (q + 1.0_dp)*Sigma_plus - 3.0_dp*Sigma_plus - 1.0_dp/3.0_dp*(udot1**2 + Sqrt3*Ahat1*udot1) + 1.0_dp/6.0_dp*(udot2**2 + Sqrt3*Ahat2*udot2) &
                        -Sqrt3/2.0_dp*Nhat*(udot2 - TwoSqrt3*Ahat2) + (Sqrt3*Sigma3*R3 + 3.0_dp*Sigma2**2) &
                        - (2.0_dp*N_times**2 + 2.0_dp*N_plus**2 - Nhat**2) - 3.0_dp/2.0_dp*T_11_down + 1.0_dp/2.0_dp*(T_11_down + T_22_down + T_33_down)

        ! Sigma_plus with udot terms simplified
        ! sources(:,:,8) = (q + 1.0_dp)*Sigma_plus - 3.0_dp*Sigma_plus - 1.0_dp/3.0_dp*(Sqrt3*Ahat1*udot1) - 1.0_dp/6.0_dp*(Sqrt3*Ahat2*udot2) &
        !                 -Sqrt3/2.0_dp*Nhat*(udot2 - TwoSqrt3*Ahat2) + (Sqrt3*Sigma3*R3 + 3.0_dp*Sigma2**2) &
        !                 - (2.0_dp*N_times**2 + 2.0_dp*N_plus**2 - Nhat**2) - 3.0_dp/2.0_dp*T_11_down + 1.0_dp/2.0_dp*(T_11_down + T_22_down + T_33_down)

        sources(:,:,9) = (q + 1.0_dp)*Sigma_minus - 3.0_dp*Sigma_minus + 1.0_dp/(TwoSqrt3)*(udot2**2 + Sqrt3*Ahat2*udot2) - N_times*(udot1 - TwoSqrt3*Ahat1) &
                        + 0.5_dp*Nhat*(udot2 - TwoSqrt3*Ahat2) + (Sigma3*R3 - TwoSqrt3*Sigma_times**2 - Sqrt3*Sigma2**2) & 
                        +  Sqrt3*(Nhat**2 + 2.0_dp*N_plus**2) + Sqrt3/(2.0_dp)*(T_22_down - T_33_down)

        ! Sigma_minus with udot terms simplified
        ! sources(:,:,9) = (q + 1.0_dp)*Sigma_minus - 3.0_dp*Sigma_minus + 1.0_dp/(TwoSqrt3)*(Sqrt3*Ahat2*udot2) - N_times*(udot1 - TwoSqrt3*Ahat1) &
        !                 + 0.5_dp*Nhat*(udot2 - TwoSqrt3*Ahat2) + (Sigma3*R3 - TwoSqrt3*Sigma_times**2 - Sqrt3*Sigma2**2) & 
        !                 +  Sqrt3*(Nhat**2 + 2.0_dp*N_plus**2) + Sqrt3/(2.0_dp)*(T_22_down - T_33_down)


        sources(:,:,10) = (q + 1.0_dp)*Sigma_times - 3.0_dp*Sigma_times + N_plus*(TwoSqrt3*Ahat1 - udot1) + TwoSqrt3*Sigma_times*Sigma_minus + Sigma2*(R3 + Sqrt3*Sigma3) &
                            - TwoSqrt3*N_times*N_plus + Sqrt3*T_23_down

        sources(:,:,11) = (q + 1.0_dp)*Sigma2 - 3.0_dp*Sigma2 + N_plus*(udot2 -TwoSqrt3*Ahat2) + Sigma2*(Sqrt3*Sigma_minus - 3.0_dp*Sigma_plus) &
                        + Sigma_times*(Sqrt3*Sigma3 - R3) - TwoSqrt3*Nhat*N_plus + Sqrt3*T_13_down

        sources(:,:,12) = (q + 1.0_dp)*Sigma3 - 3.0_dp*Sigma3 + 0.5_dp*N_times*(udot2 - TwoSqrt3*Ahat2) - R3*(Sigma_minus + Sqrt3*Sigma_plus) - TwoSqrt3*Sigma2*Sigma_times &
                        - 0.5_dp*Nhat*(udot1 - TwoSqrt3*Ahat1) - TwoSqrt3*Nhat*N_times + 1.0_dp/TwoSqrt3*udot1*(udot2 + Sqrt3*Ahat2) &
                        +1.0_dp/TwoSqrt3*udot2*(udot1 +  Sqrt3*Ahat1) + Sqrt3*T_12_down

        ! Sigma3 with udot terms simplified
        ! sources(:,:,12) = (q + 1.0_dp)*Sigma3 - 3.0_dp*Sigma3 + 0.5_dp*N_times*(udot2 - TwoSqrt3*Ahat2) - R3*(Sigma_minus + Sqrt3*Sigma_plus) - TwoSqrt3*Sigma2*Sigma_times &
        !                 - 0.5_dp*Nhat*(udot1 - TwoSqrt3*Ahat1) - TwoSqrt3*Nhat*N_times + 1.0_dp/TwoSqrt3*udot1*(Sqrt3*Ahat2) &
        !                 +1.0_dp/TwoSqrt3*udot2*(Sqrt3*Ahat1) + Sqrt3*T_12_down


        sources(:,:,13) = (q + 1.0_dp)*Ahat1 - (1.0_dp/Sqrt3*udot1 + Ahat1) - 2.0_dp*Sigma_plus*(1.0_dp/TwoSqrt3*udot1 + 2.0_dp*Ahat1) + Sigma3*(0.5_dp*udot2 + TwoSqrt3*Ahat2) &
                        + R3*(1.0_dp/TwoSqrt3*udot2 - Ahat2) - TwoSqrt3*N_times*Sigma_minus - Sqrt3*Nhat*Sigma3 - TwoSqrt3*N_plus*Sigma_times &
                        + Sqrt3*T_01_down

        sources(:,:,14) = (q + 1.0_dp)*Ahat2 - (1.0_dp/Sqrt3*udot2 + Ahat2) + (Sigma_plus + Sqrt3*Sigma_minus)*(1.0_dp/TwoSqrt3*udot2 + 2.0_dp*Ahat2) &
                        + Sigma3*(0.5_dp*udot1 + TwoSqrt3*Ahat1) - R3*(1.0_dp/TwoSqrt3*udot1 - Ahat1) - Nhat*(3.0_dp*Sigma_plus - Sqrt3*Sigma_minus) &
                        + Sqrt3*N_times*Sigma3  + TwoSqrt3*N_plus*Sigma2 + Sqrt3*T_02_down 


        !------- Alternative Constraint Modified Ahat Equations --------
        ! delta_1 = -0.6_dp
        ! delta_2 = delta_1
        ! ! delta_2 = -1.0_dp

        ! sources(:,:,13) = (q + 1.0_dp)*Ahat1 - (1.0_dp/Sqrt3*udot1 + Ahat1) - 2.0_dp*Sigma_plus*(1.0_dp/TwoSqrt3*udot1 + (-3.0_dp*delta_1 - 1.0_dp)*Ahat1) + Sigma3*(0.5_dp*udot1 + Sqrt3*(-3.0_dp*delta_1 - 1.0_dp)*Ahat2) &
        !                 + R3*(1.0_dp/TwoSqrt3*udot1 - Ahat2) + TwoSqrt3*delta_1*N_times*Sigma_minus + Sqrt3*delta_1*Nhat*Sigma3 + TwoSqrt3*delta_1*N_plus*Sigma_times &
        !                 - Sqrt3*delta_1*T_01_down  !+ 1.0_dp*C_H

        ! sources(:,:,14) = (q + 1.0_dp)*Ahat2 - (1.0_dp/Sqrt3*udot2 + Ahat2) + (Sigma_plus + Sqrt3*Sigma_minus)*(1.0_dp/TwoSqrt3*udot2 - (1.0_dp + 3.0_dp*delta_2)*Ahat2) &
        !                 + Sigma3*(0.5_dp*udot1 - Sqrt3*(1.0_dp + 3.0_dp*delta_2)*Ahat1) - R3*(1.0_dp/TwoSqrt3*udot1 - Ahat1) + delta_2*Nhat*(3.0_dp*Sigma_plus - Sqrt3*Sigma_minus) &
        !                 - Sqrt3*delta_2*N_times*Sigma3 - TwoSqrt3*delta_2*N_plus*Sigma2 - Sqrt3*delta_2*T_02_down  !+ 1.0_dp*C_H
        !-------------


        sources(:,:,15) = (q + 1.0_dp)*Nhat  - Nhat*(Sigma_plus + Sqrt3*Sigma_minus + 1.0_dp) - N_times*(R3 - Sqrt3*Sigma3) + 1.0_dp/TwoSqrt3*udot1*(R3 - Sqrt3*Sigma3) &
                        + 1.0_dp/TwoSqrt3*udot2*(-3.0_dp*Sigma_plus + Sqrt3*Sigma_minus)

        sources(:,:,16) = (q + 1.0_dp)*N_plus + N_plus*(2.0_dp*Sigma_plus - TwoSqrt3*Sigma_minus - 1.0_dp) + TwoSqrt3*Sigma2*Nhat + TwoSqrt3*N_times*Sigma_times - udot1*Sigma_times &
                            + udot2*Sigma2

        sources(:,:,17) = (q + 1.0_dp)*N_times  + N_times*(2.0_dp*Sigma_plus - 1.0_dp) + Nhat*(Sqrt3*Sigma3 + R3) - udot1*Sigma_minus + 0.5_dp*udot2*(Sigma3 + 1.0_dp/Sqrt3*R3)


        !---------------- Fluid Source -----------------------!


        ! Compute *Total* Stress-Energy Tensor Components (Both indices down!)
        ! T_00_down = T_00
        ! T_01_down = -T_01
        ! T_02_down = -T_02
        ! T_03_down = -T_03
        ! T_11_down = Gamma2*(mu + pressure)*nu1**2 + pressure
        ! T_12_down = Gamma2*(mu + pressure)*nu1*nu2
        ! T_13_down = Gamma2*(mu + pressure)*nu1*nu3
        ! T_22_down = Gamma2*(mu + pressure)*nu2**2 + pressure
        ! T_23_down = Gamma2*(mu + pressure)*nu2*nu3
        ! T_33_down = Gamma2*(mu + pressure)*nu3**2 + pressure

        ! T_11 = T_11_down
        ! T_12 = T_12_down
        ! T_13 = T_13_down
        ! T_22 = T_22_down
        ! T_23 = T_23_down
        ! T_33 = T_33_down

        ! sources(:,:,18) = 2.0_dp*(q + 1.0_dp)*T_00 + udot1*T_01 + udot2*T_02 - 3.0_dp*T_00 + 2.0_dp*(Sqrt3*Ahat1 - udot1)*T_01 + 2.0_dp*(Sqrt3*Ahat2 - udot2)*T_02 &
        !                 - (T_11 + T_22 + T_33) + 2.0_dp*Sigma_plus*T_11 - (Sigma_plus + Sqrt3*Sigma_minus)*T_22 - (Sigma_plus - Sqrt3*Sigma_minus)*T_33 - TwoSqrt3*Sigma3*T_12 &
        !                 - TwoSqrt3*Sigma2*T_13 - TwoSqrt3*Sigma_times*T_23

        ! sources(:,:,19) = 2.0_dp*(q + 1.0_dp)*T_01 + udot1*T_11 + udot2*T_12 - (4.0_dp - 2.0_dp*Sigma_plus)*T_01 - udot1*T_00 + (3.0_dp*Sqrt3*Ahat1 - udot1)*T_11 &
        !                 + (3.0_dp*Sqrt3*Ahat2 - udot2)*T_12 - Sqrt3*Ahat1*(T_11 + T_22 + T_33) - T_02*(R3 + Sqrt3*Sigma3) - TwoSqrt3*Sigma2*T_03 &
        !                 - Sqrt3*Nhat*T_12 - TwoSqrt3*N_plus*T_23 - Sqrt3*N_times*(T_22 - T_33)


        ! sources(:,:,20) = 2.0_dp*(q + 1.0_dp)*T_02 + udot1*T_12 + udot2*T_22 - (4.0_dp + Sigma_plus + Sqrt3*Sigma_minus)*T_02 - udot2*T_00 + (3.0_dp*Sqrt3*Ahat1 - udot1)*T_12 &
        !                 + (3.0_dp*Sqrt3*Ahat2 - udot2)*T_22 - Sqrt3*Ahat2*(T_11 + T_22 + T_33) + (R3 - Sqrt3*Sigma3)*T_01 - TwoSqrt3*Sigma_times*T_03 &
        !                 + Sqrt3*N_times*T_12 + TwoSqrt3*N_plus*T_13 + Sqrt3*Nhat*(T_11 - T_33)

        ! sources(:,:,21) = 2.0_dp*(q + 1.0_dp)*T_03 + udot1*T_13 + udot2*T_23 - (4.0_dp + Sigma_plus - Sqrt3*Sigma_minus)*T_03 + (3.0_dp*Sqrt3*Ahat1 - udot1)*T_13 &
        !                 + (3.0_dp*Sqrt3*Ahat2 - udot2)*T_23 - Sqrt3*N_times*T_13 + Sqrt3*Nhat*T_23



        sources(:,:,18) = 2.0_dp*(q + 1.0_dp)*T_00 + 0.0_dp*udot1*T_01 + 0.0_dp*udot2*T_02 - 3.0_dp*T_00 + 2.0_dp*(Sqrt3*Ahat1 - udot1)*T_01 + 2.0_dp*(Sqrt3*Ahat2 - udot2)*T_02 &
                        - (T_11 + T_22 + T_33) + 2.0_dp*Sigma_plus*T_11 - (Sigma_plus + Sqrt3*Sigma_minus)*T_22 - (Sigma_plus - Sqrt3*Sigma_minus)*T_33 - TwoSqrt3*Sigma3*T_12 &
                        - TwoSqrt3*Sigma2*T_13 - TwoSqrt3*Sigma_times*T_23

        sources(:,:,19) = 2.0_dp*(q + 1.0_dp)*T_01 + 0.0_dp*udot1*T_11 + 0.0_dp*udot2*T_12 - (4.0_dp - 2.0_dp*Sigma_plus)*T_01 - udot1*T_00 + (3.0_dp*Sqrt3*Ahat1 - udot1)*T_11 &
                        + (3.0_dp*Sqrt3*Ahat2 - udot2)*T_12 - Sqrt3*Ahat1*(T_11 + T_22 + T_33) - T_02*(R3 + Sqrt3*Sigma3) - TwoSqrt3*Sigma2*T_03 &
                        - Sqrt3*Nhat*T_12 - TwoSqrt3*N_plus*T_23 - Sqrt3*N_times*(T_22 - T_33)


        sources(:,:,20) = 2.0_dp*(q + 1.0_dp)*T_02 + 0.0_dp*udot1*T_12 + 0.0_dp*udot2*T_22 - (4.0_dp + Sigma_plus + Sqrt3*Sigma_minus)*T_02 - udot2*T_00 + (3.0_dp*Sqrt3*Ahat1 - udot1)*T_12 &
                        + (3.0_dp*Sqrt3*Ahat2 - udot2)*T_22 - Sqrt3*Ahat2*(T_11 + T_22 + T_33) + (R3 - Sqrt3*Sigma3)*T_01 - TwoSqrt3*Sigma_times*T_03 &
                        + Sqrt3*N_times*T_12 + TwoSqrt3*N_plus*T_13 + Sqrt3*Nhat*(T_11 - T_33)

        sources(:,:,21) = 2.0_dp*(q + 1.0_dp)*T_03 + 0.0_dp*udot1*T_13 + 0.0_dp*udot2*T_23 - (4.0_dp + Sigma_plus - Sqrt3*Sigma_minus)*T_03 + (3.0_dp*Sqrt3*Ahat1 - udot1)*T_13 &
                        + (3.0_dp*Sqrt3*Ahat2 - udot2)*T_23 - Sqrt3*N_times*T_13 + Sqrt3*Nhat*T_23


        ! sources(:,:,18) = 0.0_dp
        ! sources(:,:,19) = 0.0_dp
        ! sources(:,:,20) = 0.0_dp
        ! sources(:,:,21) = 0.0_dp


        contains 

        !--------- Frame Derivative Functions ------------------!
        function e1(f) result(df)
            real(dp), intent(in) :: f(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
            real(dp) :: df1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), df2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                         df(1:Nx, 1:Ny)

            df1 = FD_C2_fun(dx,Nx,Ngz,1,f)
            df2 = FD_C2_fun(dy,Nx,Ngz,2,f)

            df = E11(1:Nx,1:Ny)*df1(1:Nx,1:Ny) + E12(1:Nx,1:Ny)*df2(1:Nx,1:Ny)
        end function e1

        function e2(f) result(df)
            real(dp), intent(in) :: f(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
            real(dp) :: df1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), df2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                         df(1:Nx, 1:Ny)

            df1 = FD_C2_fun(dx,Nx,Ngz,1,f)
            df2 = FD_C2_fun(dy,Nx,Ngz,2,f)

            df = E21(1:Nx,1:Ny)*df1(1:Nx,1:Ny) + E22(1:Nx,1:Ny)*df2(1:Nx,1:Ny)
        end function e2
        



    end subroutine compute_sources

    !########################################################
    !# Compute RHS of PDE
    !########################################################


    subroutine einstein_euler_compute_rhs(this,t,u,cgrid,dudt)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: dudt(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)

        ! Frame Variables
        real(dp) :: E11(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E12(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    E13(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E21(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    E22(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), E23(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    E33(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        
        ! Gravitational Variables
        real(dp) :: Sigma_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Sigma_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Sigma_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Sigma3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Sigma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), N_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    N_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Nhat(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Ahat1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), Ahat2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        ! Fluid Variables
        real(dp) :: T_00(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_01(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_02(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_03(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), & ! Stress-Energy components with both indices up!
                    T_11(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_12(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_13(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_22(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    T_23(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), T_33(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz) 
        real(dp) :: cons_fluid(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: K, n
        real(dp) :: mu(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu_norm(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), pressure(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Gamma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)


        ! Reconstructed Primitive/Conserved Variables
        real(dp) :: prims_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: prims_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: prims_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: prims_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: cons_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: cons_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: cons_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: cons_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)


        ! Reconstructed Gravitational Variables
        real(dp) :: grav_flux_vars(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5)
        real(dp) :: grav_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5)
        real(dp) :: grav_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5)
        real(dp) :: grav_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5)
        real(dp) :: grav_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,5)


        ! Fluid Fluxes (F1 =  x-direction, F2 = y-direction)
        real(dp) :: flux_F1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), &
                    flux_F2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: flux_F1_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), &
                    flux_F1_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)
        real(dp) :: flux_F2_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4), &
                    flux_F2_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,4)


        ! Gauge Variables
        real(dp) :: alpha(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    R3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    udot1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    udot2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    alpha_e1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    alpha_e2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

            


        ! Auxiliary Variables
        integer :: Nvar, Nx, Ny, Ngz, i, j, l
        real(dp) :: dx, dy, KO_eps
        real(dp) :: char_speed_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: char_speed_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        
        ! Sources
        real(dp) :: sources(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)

        ! Define parameters for frequently used square roots etc.
        real(dp), parameter :: Sqrt3 = sqrt(3.0_dp), TwoSqrt3 = 2.0_dp*sqrt(3.0_dp)
        real(dp) :: delta_1, delta_2

        dx = cgrid%dx
        dy = cgrid%dy
        Ngz = cgrid%Ngz
        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Nvar = this%Nvar
        
        ! Initialise time derivative
        dudt(:,:,:) = 0.0_dp

        ! Assign solution variables
        E11 = u(:,:,1)
        E12 = u(:,:,2)
        E13 = u(:,:,3)
        E21 = u(:,:,4)
        E22 = u(:,:,5)
        E23 = u(:,:,6)
        E33 = u(:,:,7)
        Sigma_plus = u(:,:,8)
        Sigma_minus = u(:,:,9)
        Sigma_times = u(:,:,10)
        Sigma2 = u(:,:,11)
        Sigma3 = u(:,:,12)
        Ahat1 = u(:,:,13)
        Ahat2 = u(:,:,14)
        Nhat = u(:,:,15)
        N_plus = u(:,:,16)
        N_times = u(:,:,17)
        T_00 = u(:,:,18)
        T_01 = u(:,:,19)
        T_02 = u(:,:,20)
        T_03 = u(:,:,21)


        !#---------------------------------------
        !# Reconstruct Primitive Variables
        !#---------------------------------------
        cons_fluid(:,:,1) = T_00
        cons_fluid(:,:,2) = T_01
        cons_fluid(:,:,3) = T_02
        cons_fluid(:,:,4) = T_03

        call conserved_to_primitive(this,cgrid,t,cons_fluid,prims)
        ! prims(:,:,:) = 0.0_dp ! Vacuum only!

        ! call linear_reconstruct(4,cgrid,prims,prims_plus_x,prims_minus_x,prims_plus_y,prims_minus_y)
        call WENO5_reconstruct(4,cgrid,prims,prims_plus_x,prims_minus_x,prims_plus_y,prims_minus_y)

        ! call primitive_to_conserved(this,cgrid,t,prims_plus_x,cons_plus_x)
        ! call primitive_to_conserved(this,cgrid,t,prims_minus_x,cons_minus_x)
        ! call primitive_to_conserved(this,cgrid,t,prims_plus_y,cons_plus_y)
        ! call primitive_to_conserved(this,cgrid,t,prims_minus_y,cons_minus_y)



        !#---------------------------------------
        !# Gauge Quantities
        !#---------------------------------------
        R3 = 0.0_dp 
        ! R3 = -sqrt(3.0_dp)*Sigma3
        ! alpha = 1.0_dp
        ! udot1 = 0.0_dp
        ! udot2 = 0.0_dp

        !------- CMC Slicing -------

        this%H = 1.0_dp/3.0_dp*exp(-t) ! 3*H = exp(-t)
        ! ! H = 1.0_dp/(3.0_dp*t) ! 3*H = 1/t

        call compute_CMC_lapse(this,t,cgrid,u,prims,alpha)
        this%lapse = alpha
        udot1(1:Nx,1:Ny) = alpha(1:Nx,1:Ny)**(-1)*e1(alpha) ! e1 function only applies to interior point!
        udot2(1:Nx,1:Ny) = alpha(1:Nx,1:Ny)**(-1)*e2(alpha)
        alpha_e1(1:Nx,1:Ny) = e1(alpha) 
        alpha_e2(1:Nx,1:Ny) = e2(alpha)

        ! Update Boundaries
        udot1(Nx+1:Nx+Ngz,:) = udot1(1:Ngz,:)
        udot1(:,Ny+1:Ny+Ngz) = udot1(:,1:Ngz)
        udot1(1-Ngz:0,:)     = udot1(Nx-Ngz+1:Nx,:)
        udot1(:,1-Ngz:0)     = udot1(:,Ny-Ngz+1:Ny)

        udot2(Nx+1:Nx+Ngz,:) = udot2(1:Ngz,:)
        udot2(:,Ny+1:Ny+Ngz) = udot2(:,1:Ngz)
        udot2(1-Ngz:0,:)     = udot2(Nx-Ngz+1:Nx,:)
        udot2(:,1-Ngz:0)     = udot2(:,Ny-Ngz+1:Ny)


        alpha_e1(Nx+1:Nx+Ngz,:) = alpha_e1(1:Ngz,:)
        alpha_e1(:,Ny+1:Ny+Ngz) = alpha_e1(:,1:Ngz)
        alpha_e1(1-Ngz:0,:)     = alpha_e1(Nx-Ngz+1:Nx,:)
        alpha_e1(:,1-Ngz:0)     = alpha_e1(:,Ny-Ngz+1:Ny)

        alpha_e2(Nx+1:Nx+Ngz,:) = alpha_e2(1:Ngz,:)
        alpha_e2(:,Ny+1:Ny+Ngz) = alpha_e2(:,1:Ngz)
        alpha_e2(1-Ngz:0,:)     = alpha_e2(Nx-Ngz+1:Nx,:)
        alpha_e2(:,1-Ngz:0)     = alpha_e2(:,Ny-Ngz+1:Ny)


        !#-------------------------------------------------------
        !# Reconstruct Gravitational Variables for Fluid Fluxes
        !#------------------------------------------------------

        grav_flux_vars(:,:,1) = alpha
        grav_flux_vars(:,:,2) = E11
        grav_flux_vars(:,:,3) = E12
        grav_flux_vars(:,:,4) = E21
        grav_flux_vars(:,:,5) = E22

        ! call linear_reconstruct(5,cgrid,grav_flux_vars,grav_plus_x,grav_minus_x,grav_plus_y,grav_minus_y)

        call WENO5_reconstruct(5,cgrid,grav_flux_vars,grav_plus_x,grav_minus_x,grav_plus_y,grav_minus_y)


        !----------------------------------------
        ! Compute Auxiliary Stress-Energy Terms
        !----------------------------------------

        mu = prims(:,:,1)
        nu1 = prims(:,:,2)
        nu2 = prims(:,:,3)
        nu3 = prims(:,:,4)

        ! Auxiliary Fluid Variables
        nu_norm = nu1**2 + nu2**2 + nu3**2
        Gamma2 = 1.0_dp/(1.0_dp - nu_norm)
        K = this%K
        n = this%n
        pressure = K*(3.0_dp*this%H**2)**(1/n)*mu**((n + 1.0_dp)/n)
       

        ! Stress-Energy Terms (Both indices up!)
        T_11 = Gamma2*(mu + pressure)*nu1**2 + pressure
        T_12 = Gamma2*(mu + pressure)*nu1*nu2
        T_13 = Gamma2*(mu + pressure)*nu1*nu3
        T_22 = Gamma2*(mu + pressure)*nu2**2 + pressure
        T_23 = Gamma2*(mu + pressure)*nu2*nu3
        T_33 = Gamma2*(mu + pressure)*nu3**2 + pressure

        !#---------------------------------------
        !# Compute characteristic speeds
        !#---------------------------------------

        call compute_characteristic_speeds_x1(this,cgrid,t,grav_plus_x,grav_minus_x,prims_plus_x,prims_minus_x,char_speed_x)

        call compute_characteristic_speeds_x2(this,cgrid,t,grav_plus_y,grav_minus_y,prims_plus_y,prims_minus_y,char_speed_y)

        !#---------------------------------------
        !# Compute Source Terms
        !#---------------------------------------

        call compute_sources(this,t,cgrid,u,prims,sources)


        !#---------------------------------------
        !# Compute Fluid Fluxes
        !#---------------------------------------

        ! call compute_fluid_flux_F1(this,cgrid,t,grav_plus_x,grav_minus_x,prims_plus_x,prims_minus_x,flux_F1_plus,flux_F1_minus)

        ! call compute_fluid_flux_F2(this,cgrid,t,grav_plus_y,grav_minus_y,prims_plus_y,prims_minus_y,flux_F2_plus,flux_F2_minus)

        
        ! call local_lax_friedrichs(cgrid,4,flux_F1_plus,flux_F1_minus,cons_plus_x,cons_minus_x,char_speed_x,flux_F1)
        ! call local_lax_friedrichs(cgrid,4,flux_F2_plus,flux_F2_minus,cons_plus_y,cons_minus_y,char_speed_y,flux_F2)
        

        !#---------------------------------------
        !# Compute time derivatives
        !#--------------------------------------- 

        !---------------- Frame Coordinate Components -------------!

        ! E11
        dudt(1:Nx,1:Ny,1) = alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,1)

        ! E12
        dudt(1:Nx,1:Ny,2) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,2)

        ! E13
        dudt(1:Nx,1:Ny,3) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,3)

        ! E21
        dudt(1:Nx,1:Ny,4) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,4)

        ! E22
        dudt(1:Nx,1:Ny,5) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,5)

        ! E23
        dudt(1:Nx,1:Ny,6) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,6)

        ! E33
        dudt(1:Nx,1:Ny,7) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,7)

        !---------------- Gravitational Variables -----------------!

        ! ! Sigma_Plus
        dudt(1:Nx,1:Ny,8) = alpha(1:Nx,1:Ny)*( 1.0_dp/Sqrt3*e1(Ahat1) - 1.0_dp/TwoSqrt3*e2(Ahat2)- Sqrt3/2.0_dp*e2(Nhat)&
                            -1.0_dp/3.0_dp*e1(udot1)+ 1.0_dp/6.0_dp*e2(udot2) &
                            + sources(1:Nx,1:Ny,8))

        ! Sigma_Plus with udot terms simplified
        ! dudt(1:Nx,1:Ny,8) = alpha(1:Nx,1:Ny)*( 1.0_dp/Sqrt3*e1(Ahat1) - 1.0_dp/TwoSqrt3*e2(Ahat2) - Sqrt3/2.0_dp*e2(Nhat) &
        !                     + sources(1:Nx,1:Ny,8)) -1.0_dp/3.0_dp*e1(alpha_e1) + 1.0_dp/6.0_dp*e2(alpha_e2) 

        ! Sigma_Minus
        dudt(1:Nx,1:Ny,9) = alpha(1:Nx,1:Ny)*( -e1(N_times) -0.5_dp*e2(Ahat2)+ 0.5_dp*e2(Nhat)+ 1.0_dp/TwoSqrt3*e2(udot2) &
                            + sources(1:Nx,1:Ny,9))     
                            
        ! Sigma_Minus with udot terms simplified
        ! dudt(1:Nx,1:Ny,9) = alpha(1:Nx,1:Ny)*( -e1(N_times) -0.5_dp*e2(Ahat2) + 0.5_dp*e2(Nhat)  &
        !                     + sources(1:Nx,1:Ny,9))   + 1.0_dp/TwoSqrt3*e2(alpha_e2)

        ! Sigma_Times
        dudt(1:Nx,1:Ny,10) = alpha(1:Nx,1:Ny)*( -e1(N_plus) + sources(1:Nx,1:Ny,10))

        ! Sigma2
        dudt(1:Nx,1:Ny,11) = alpha(1:Nx,1:Ny)*( e2(N_plus) + sources(1:Nx,1:Ny,11))

        ! Sigma3
        dudt(1:Nx,1:Ny,12) = alpha(1:Nx,1:Ny)*(-0.5_dp*e1(Nhat) - 0.5_dp*e1(Ahat2) -0.5_dp*e2(Ahat1)+ 0.5_dp*e2(N_times)&
                            + 1.0_dp/TwoSqrt3*e1(udot2)+ 1.0_dp/TwoSqrt3*e2(udot1) + sources(1:Nx,1:Ny,12))

        ! Sigma3 with udot terms simplified
        ! dudt(1:Nx,1:Ny,12) = alpha(1:Nx,1:Ny)*(-0.5_dp*e1(Nhat) - 0.5_dp*e1(Ahat2) -0.5_dp*e2(Ahat1) + 0.5_dp*e2(N_times) &
        !                      + sources(1:Nx,1:Ny,12)) + 1.0_dp/TwoSqrt3*e1(alpha_e2) + 1.0_dp/TwoSqrt3*e2(alpha_e1)


        ! Ahat1 
        dudt(1:Nx,1:Ny,13) = alpha(1:Nx,1:Ny)*(1.0_dp/Sqrt3*e1(Sigma_plus) - 0.5_dp*e2(Sigma3) + 1.0_dp/TwoSqrt3*e2(R3)&
                            + sources(1:Nx,1:Ny,13))

        ! Ahat2
        dudt(1:Nx,1:Ny,14) = alpha(1:Nx,1:Ny)*(-0.5_dp*e1(Sigma3)- 1.0_dp/TwoSqrt3*e2(Sigma_plus)- 0.5_dp*e2(Sigma_minus) -1.0_dp/TwoSqrt3*e1(R3)+ sources(1:Nx,1:Ny,14))


        ! Ahat1 w/ Alternative Constraint Modification
        ! delta_1 = -0.6_dp
        ! delta_2 = delta_1
        ! dudt(1:Nx,1:Ny,13) = alpha(1:Nx,1:Ny)*(-2.0_dp/Sqrt3*(delta_1 + 0.5_dp)*e1(Sigma_plus) + (delta_1 + 0.5_dp)*e2(Sigma3) + 1.0_dp/TwoSqrt3*e2(R3) &
        !                     + sources(1:Nx,1:Ny,13))

        ! ! Ahat2 w/ Alternative Constraint Modification
        ! dudt(1:Nx,1:Ny,14) = alpha(1:Nx,1:Ny)*((delta_2 + 0.5_dp)*e1(Sigma3) + 1.0_dp/Sqrt3*(delta_2 + 0.5_dp)*e2(Sigma_plus) + (delta_2 + 0.5_dp)*e2(Sigma_minus) -1.0_dp/TwoSqrt3*e1(R3) + sources(1:Nx,1:Ny,14))

        ! Nhat
        dudt(1:Nx,1:Ny,15) = alpha(1:Nx,1:Ny)*(1.0_dp/TwoSqrt3*e1(R3) -0.5_dp*e1(Sigma3) - Sqrt3/2.0_dp*e2(Sigma_plus) + 0.5_dp*e2(Sigma_minus) &
                             + sources(1:Nx,1:Ny,15))

        ! N_plus
        dudt(1:Nx,1:Ny,16) = alpha(1:Nx,1:Ny)*(-e1(Sigma_times) + e2(Sigma2) + sources(1:Nx,1:Ny,16))

        ! N_times
        dudt(1:Nx,1:Ny,17) = alpha(1:Nx,1:Ny)*(-e1(Sigma_minus) + 0.5_dp*e2(Sigma3) + 1.0_dp/TwoSqrt3*e2(R3) + sources(1:Nx,1:Ny,17))


        !---------------- Fluid Variables -----------------------!

        ! T^{00}
        ! dudt(1:Nx,1:Ny,18) = -1.0_dp/dx*(flux_F1(1:Nx,1:Ny,1) - flux_F1(0:Nx-1,1:Ny,1)) -1.0_dp/dy*(flux_F2(1:Nx,1:Ny,1) - flux_F2(1:Nx,0:Ny-1,1)) &
        !                     + alpha(1:Nx,1:Ny)*(T_01(1:Nx,1:Ny)*(Dx1(E11) + Dx2(E12)) + T_02(1:Nx,1:Ny)*(Dx1(E21) + Dx2(E22)) + sources(1:Nx,1:Ny,18))

        ! ! T^{01}
        ! dudt(1:Nx,1:Ny,19) = -1.0_dp/dx*(flux_F1(1:Nx,1:Ny,2) - flux_F1(0:Nx-1,1:Ny,2)) -1.0_dp/dy*(flux_F2(1:Nx,1:Ny,2) - flux_F2(1:Nx,0:Ny-1,2)) &
        !                     + alpha(1:Nx,1:Ny)*(T_11(1:Nx,1:Ny)*(Dx1(E11) + Dx2(E12)) + T_12(1:Nx,1:Ny)*(Dx1(E21) + Dx2(E22)) + sources(1:Nx,1:Ny,19))

        ! ! T^{02}
        ! dudt(1:Nx,1:Ny,20) = -1.0_dp/dx*(flux_F1(1:Nx,1:Ny,3) - flux_F1(0:Nx-1,1:Ny,3)) -1.0_dp/dy*(flux_F2(1:Nx,1:Ny,3) - flux_F2(1:Nx,0:Ny-1,3)) &
        !                     + alpha(1:Nx,1:Ny)*(T_12(1:Nx,1:Ny)*(Dx1(E11) + Dx2(E12)) + T_22(1:Nx,1:Ny)*(Dx1(E21) + Dx2(E22)) + sources(1:Nx,1:Ny,20))

        ! ! T^{03}
        ! dudt(1:Nx,1:Ny,21) = -1.0_dp/dx*(flux_F1(1:Nx,1:Ny,4) - flux_F1(0:Nx-1,1:Ny,4)) -1.0_dp/dy*(flux_F2(1:Nx,1:Ny,4) - flux_F2(1:Nx,0:Ny-1,4)) &
        !                     + alpha(1:Nx,1:Ny)*(T_13(1:Nx,1:Ny)*(Dx1(E11) + Dx2(E12)) + T_23(1:Nx,1:Ny)*(Dx1(E21) + Dx2(E22)) + sources(1:Nx,1:Ny,21))



        ! T^{00}
        ! dudt(1:Nx,1:Ny,18) = -e1(alpha*T_01)- e2(alpha*T_02)+ alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,18)

        ! ! T^{01}
        ! dudt(1:Nx,1:Ny,19) = -e1(alpha*T_11)- e2(alpha*T_12) + alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,19)

        ! ! T^{02}
        ! dudt(1:Nx,1:Ny,20) = -e1(alpha*T_12)- e2(alpha*T_22) + alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,20)

        ! ! T^{03}
        ! dudt(1:Nx,1:Ny,21) = -e1(alpha*T_13)- e2(alpha*T_23) + alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,21)


        ! T^{00}
        dudt(1:Nx,1:Ny,18) = alpha(1:Nx,1:Ny)*(-e1(T_01) - e2(T_02) + sources(1:Nx,1:Ny,18))

        ! T^{01}
        dudt(1:Nx,1:Ny,19) = alpha(1:Nx,1:Ny)*(-e1(T_11) - e2(T_12) + sources(1:Nx,1:Ny,19))

        ! T^{02}
        dudt(1:Nx,1:Ny,20) = alpha(1:Nx,1:Ny)*(-e1(T_12) - e2(T_22) + sources(1:Nx,1:Ny,20))

        ! T^{03}
        dudt(1:Nx,1:Ny,21) = alpha(1:Nx,1:Ny)*(-e1(T_13) - e2(T_23) + sources(1:Nx,1:Ny,21))


        ! --------- Vacuum Test ---------
        ! dudt(1:Nx,1:Ny,18) = 0.0_dp
        ! dudt(1:Nx,1:Ny,19) = 0.0_dp
        ! dudt(1:Nx,1:Ny,20) = 0.0_dp
        ! dudt(1:Nx,1:Ny,21) = 0.0_dp

        !----------------- Lapse Equation (For storage purposes only!) --------------
        dudt(1:Nx,1:Ny,22) = 0.0_dp


        

        contains

        !--------- Coordinate Derivative Functions ---------------!
        function Dx1(f) result(df)
            real(dp), intent(in) :: f(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
            real(dp) :: df1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), df(1:Nx, 1:Ny)

            df1 = FD_C2_fun(dx,Nx,Ngz,1,f)

            df = df1(1:Nx,1:Ny)
        end function Dx1

        function Dx2(f) result(df)
            real(dp), intent(in) :: f(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
            real(dp) :: df1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                         df(1:Nx, 1:Ny)

            df1 = FD_C2_fun(dx,Nx,Ngz,2,f)

            df = df1(1:Nx,1:Ny)
        end function Dx2

        !--------- Frame Derivative Functions ------------------!
        function e1(f) result(df)
            real(dp), intent(in) :: f(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
            real(dp) :: df1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), df2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                         df(1:Nx, 1:Ny)

            df1 = FD_C2_fun(dx,Nx,Ngz,1,f)
            df2 = FD_C2_fun(dy,Nx,Ngz,2,f)

            df = E11(1:Nx,1:Ny)*df1(1:Nx,1:Ny) + E12(1:Nx,1:Ny)*df2(1:Nx,1:Ny)
        end function e1

        function e2(f) result(df)
            real(dp), intent(in) :: f(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
            real(dp) :: df1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), df2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                         df(1:Nx, 1:Ny)

            df1 = FD_C2_fun(dx,Nx,Ngz,1,f)
            df2 = FD_C2_fun(dy,Nx,Ngz,2,f)

            df = E21(1:Nx,1:Ny)*df1(1:Nx,1:Ny) + E22(1:Nx,1:Ny)*df2(1:Nx,1:Ny)
        end function e2

            
    end subroutine einstein_euler_compute_rhs



end module einstein_euler_mod