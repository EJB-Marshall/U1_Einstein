module einstein_euler_mod
    use real_type_mod, only: dp
    use pde_system_mod
    use grid_mod
    use diff_op_mod
    use read_parameters_mod, only: Nx, Ny, Ngz, aux1, aux2
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)


    type, extends(pde_system) :: einstein_euler
    real(dp) :: K ! Fluid sound speed squared
    real(dp) :: lmbda ! Cosmological Constant

    contains 

    procedure :: system_init => einstein_euler_init
    procedure :: compute_rhs => einstein_euler_compute_rhs
    procedure :: apply_BCs => einstein_euler_apply_BCs
    procedure :: compute_sources
    procedure :: compute_characteristic_speeds_x1
    procedure :: compute_characteristic_speeds_x2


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
        this%lmbda = aux2

    
    end subroutine einstein_euler_init


    !########################################################
    !# Apply Boundary Conditions
    !########################################################
    subroutine einstein_euler_apply_BCs(this,cgrid,u)
        implicit none
        class(einstein_euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(inout) :: u(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)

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
    !# Compute Characteristic Speeds
    !########################################################

    ! Characteristic speeds along xi coordinate direction
    subroutine compute_characteristic_speeds_x1(this, t, u, alpha, char_speed_x)
        implicit none
        class(einstein_euler), intent(inout) :: this
        real(dp), intent(in) :: t
        real(dp), intent(in) :: u(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), alpha(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp), intent(out) :: char_speed_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: e11, e12, e21, e22, nu1, nu2, nu3, nu_norm, K
        real(dp) :: lam1, lam2, lam3, lam4
        integer :: i, j

        K = this%K

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                e11 = u(i,j,1)
                e12 = u(i,j,2)
                e21 = u(i,j,4)
                e22 = u(i,j,5)
                nu1 = u(i,j,20)
                nu2 = u(i,j,21)
                nu3 = u(i,j,22)
                nu_norm = nu1**2 + nu2**2 + nu3**2

                lam1 = alpha(i,j)*(e11*nu1 + e21*nu2) ! Euler lambda 1

                lam2 = (alpha(i,j)/(-1.0_dp + K*nu_norm))*((-1.0_dp + K)*(e11*nu1 + e21*nu2) &
                + sqrt(K*(nu_norm-1.0_dp)*(e11**2*(-1.0_dp + K*nu_norm - (K - 1.0_dp)*nu1**2) &
                + e21**2*(-1.0_dp + K*nu_norm - (K - 1.0_dp)*nu2**2) &
                - 2.0_dp*e11*e21*(K - 1.0_dp)*nu1*nu2)))       ! Euler lambda 2

                lam3 =  (alpha(i,j)/(-1.0_dp + K*nu_norm))*((-1.0_dp + K)*(e11*nu1 + e21*nu2) &
                - sqrt(K*(nu_norm-1.0_dp)*(e11**2*(-1.0_dp + K*nu_norm - (K - 1.0_dp)*nu1**2) &
                + e21**2*(-1.0_dp + K*nu_norm - (K - 1.0_dp)*nu2**2) &
                - 2.0_dp*e11*e21*(K - 1.0_dp)*nu1*nu2)))  ! Euler lambda 3

                lam4 = alpha(i,j)*sqrt(e11**2 + e21**2) ! Largest Gravitational Characteristic Speed
                   
                ! Compute the largest value of the characteristic speeds at each cell
                char_speed_x(i,j) = max(abs(lam1), abs(lam2), abs(lam3), abs(lam4))

            end do
        end do
                
        ! Compute the largest value of the characteristic speeds over the *entire* domain
        this%CS_x = maxval(char_speed_x(0:Nx,1:Ny))
        this%CS_x = max(this%CS_x, 1.0e-12_dp) ! Make sure CS_x doesn't return zero

        ! print *, "CS_x = ", this%CS_x


    end subroutine compute_characteristic_speeds_x1


    subroutine compute_characteristic_speeds_x2(this, t, u, alpha, char_speed_y)
        implicit none
        class(einstein_euler), intent(inout) :: this
        real(dp), intent(in) :: t
        real(dp), intent(in) :: u(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), alpha(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp), intent(out) :: char_speed_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: e11, e12, e21, e22, nu1, nu2, nu3, nu_norm, K
        real(dp) :: lam1, lam2, lam3, lam4
        integer :: i, j

        K = this%K


        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                e11 = u(i,j,1)
                e12 = u(i,j,2)
                e21 = u(i,j,4)
                e22 = u(i,j,5)
                nu1 = u(i,j,20)
                nu2 = u(i,j,21)
                nu3 = u(i,j,22)
                nu_norm = nu1**2 + nu2**2 + nu3**2

                lam1 = alpha(i,j)*(e12*nu1 + e22*nu2) ! Euler lambda 1

                lam2 = (alpha(i,j)/(-1.0_dp + K*nu_norm))*((-1.0_dp + K)*(e12*nu1 + e22*nu2) &
                + sqrt(K*(nu_norm-1.0_dp)*(e12**2*(-1.0_dp + K*nu_norm - (K - 1.0_dp)*nu1**2) &
                + e22**2*(-1.0_dp + K*nu_norm - (K - 1.0_dp)*nu2**2) &
                - 2.0_dp*e12*e22*(K - 1.0_dp)*nu1*nu2)))       ! Euler lambda 2

                lam3 =  (alpha(i,j)/(-1.0_dp + K*nu_norm))*((-1.0_dp + K)*(e12*nu1 + e22*nu2) &
                - sqrt(K*(nu_norm-1.0_dp)*(e12**2*(-1.0_dp + K*nu_norm - (K - 1.0_dp)*nu1**2) &
                + e22**2*(-1.0_dp + K*nu_norm - (K - 1.0_dp)*nu2**2) &
                - 2.0_dp*e12*e22*(K - 1.0_dp)*nu1*nu2)))  ! Euler lambda 3

                lam4 = alpha(i,j)*sqrt(e12**2 + e22**2) ! Largest Gravitational Characteristic Speed
                   
                ! Compute the largest value of the characteristic speeds at each cell
                char_speed_y(i,j) = max(abs(lam1), abs(lam2), abs(lam3), abs(lam4))



            end do
        end do
                
        ! Compute the largest value of the characteristic speeds over the *entire* domain
        this%CS_y = maxval(char_speed_y(0:Nx,1:Ny))
        this%CS_y = max(this%CS_y, 1.0e-12_dp) ! Make sure CS_y doesn't return zero

        ! print *, "CS_y = ", this%CS_y
    

    end subroutine compute_characteristic_speeds_x2

    !########################################################
    !# Compute Sources
    !########################################################

    subroutine compute_sources(this,t,u,sources)
        implicit none
        class(einstein_euler), intent(inout) :: this
        ! type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: u(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: sources(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)

        ! Frame Variables
        real(dp) :: e11(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), e12(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    e13(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), e21(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    e22(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), e23(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    e33(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)

        ! Gravitational Variables
        real(dp) :: sigma_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), sigma_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    sigma_times(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), sigma3(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    sigma2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), n_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    n_times(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), nhat(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    ahat1(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), ahat2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    H(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)

        ! Fluid Variables
        real(dp) :: zeta(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), nu1(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    nu2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), nu3(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    nu_norm(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), K


        ! Stress-Energy Tensor Components (Indices Down!)
        real(dp) :: T_00(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), T_01(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), T_02(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz),&
                    T_03(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), T_11(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), T_12(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz),&
                    T_13(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), T_22(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), T_23(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz),&
                    T_33(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), T_00_Fluid(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: lmbda ! Cosmological constant

        ! Gauge Variables
        real(dp) :: alpha(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    Omega3(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    udot1(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    udot2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)

        ! Define parameters for frequently used square roots etc.
        real(dp), parameter :: Sqrt3 = sqrt(3.0_dp), TwoSqrt3 = 2.0_dp*sqrt(3.0_dp)
        
        ! Assign solution variables
        e11 = u(:,:,1)
        e12 = u(:,:,2)
        e13 = u(:,:,3)
        e21 = u(:,:,4)
        e22 = u(:,:,5)
        e23 = u(:,:,6)
        e33 = u(:,:,7)
        sigma_plus = u(:,:,8)
        sigma_minus = u(:,:,9)
        sigma_times = u(:,:,10)
        sigma2 = u(:,:,11)
        sigma3 = u(:,:,12)
        ahat1 = u(:,:,13)
        ahat2 = u(:,:,14)
        H = u(:,:,15)
        nhat = u(:,:,16)
        n_plus = u(:,:,17)
        n_times = u(:,:,18)
        zeta = u(:,:,19)
        nu1 = u(:,:,20)
        nu2 = u(:,:,21)
        nu3 = u(:,:,22)

        ! Gauge Quantities 
        alpha = 1.0_dp
        Omega3 = 0.0_dp
        udot1 = 0.0_dp
        udot2 = 0.0_dp

        ! Auxiliary Fluid Variables
        nu_norm = nu1**2 + nu2**2 + nu3**2
        K = this%K
        lmbda = this%lmbda

        ! Compute *Total* Stress-Energy Tensor Components (Both indices down!)
        T_00_Fluid = exp(zeta - 3.0_dp*(0.0_dp+K)*t) ! For rescaled density variable
        T_00_Fluid = exp(zeta)
        T_00 = T_00_Fluid + lmbda
        T_01 = -((1.0_dp + K)*T_00_Fluid )/(1.0_dp + K*nu_norm)*nu1
        T_02 = -((1.0_dp + K)*T_00_Fluid )/(1.0_dp + K*nu_norm)*nu2
        T_03 = -((1.0_dp + K)*T_00_Fluid )/(1.0_dp + K*nu_norm)*nu3
        T_11 = ((1.0_dp + K)*T_00_Fluid )/(1.0_dp + K*nu_norm)*nu1*nu1 + ((K*(1.0_dp - nu_norm)*T_00_Fluid))/(1.0_dp + K*nu_norm) - lmbda
        T_12 = ((1.0_dp + K)*T_00_Fluid )/(1.0_dp + K*nu_norm)*nu1*nu2 
        T_13 = ((1.0_dp + K)*T_00_Fluid )/(1.0_dp + K*nu_norm)*nu1*nu3
        T_22 = ((1.0_dp + K)*T_00_Fluid )/(1.0_dp + K*nu_norm)*nu2*nu2 + ((K*(1.0_dp - nu_norm)*T_00_Fluid))/(1.0_dp + K*nu_norm) - lmbda
        T_23 = ((1.0_dp + K)*T_00_Fluid )/(1.0_dp + K*nu_norm)*nu2*nu3
        T_33 = ((1.0_dp + K)*T_00_Fluid )/(1.0_dp + K*nu_norm)*nu3*nu3 + ((K*(1.0_dp - nu_norm)*T_00_Fluid))/(1.0_dp + K*nu_norm) - lmbda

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


        !---------------- Frame Coordinate Components -------------!

        sources(:,:,1) = -(H - 2.0_dp*sigma_plus)*e11 - (Sqrt3*sigma3 + Omega3)*e21

        sources(:,:,2) = -(H - 2.0_dp*sigma_plus)*e12 - (Sqrt3*sigma3 + Omega3)*e22

        sources(:,:,3) = -(H - 2.0_dp*sigma_plus)*e13 - (Sqrt3*sigma3 + Omega3)*e23 - TwoSqrt3*sigma2*e33

        sources(:,:,4) = -(Sqrt3*sigma3 - Omega3)*e11 - (H + sigma_plus + Sqrt3*sigma_minus)*e21

        sources(:,:,5) = -(Sqrt3*sigma3 - Omega3)*e12 - (H + sigma_plus + Sqrt3*sigma_minus)*e22

        sources(:,:,6) = -(Sqrt3*sigma3 - Omega3)*e13 - (H + sigma_plus + Sqrt3*sigma_minus)*e23 - TwoSqrt3*sigma_times*e33

        sources(:,:,7) = -(H + sigma_plus - Sqrt3*sigma_minus)*e33


        !---------------- Gravitational Variables -----------------!

        sources(:,:,8) = -3.0_dp*H*sigma_plus - 1.0_dp/3.0_dp*(udot1**2 + Sqrt3*ahat1*udot1) + 1.0_dp/6.0_dp*(udot2**2 - Sqrt3*ahat2*udot2) &
                        -Sqrt3/2.0_dp*nhat*(udot2 - TwoSqrt3*ahat2) + (Sqrt3*sigma3*Omega3 + 3.0_dp*sigma2**2) &
                        - (2.0_dp*n_times**2 + 2.0_dp*n_plus**2 - nhat**2) - 0.5_dp*T_11 + 1.0_dp/6.0_dp*(T_11 + T_22 + T_33)

        sources(:,:,9) = -3.0_dp*H*sigma_minus + 1.0_dp/(TwoSqrt3)*(udot2**2 + Sqrt3*ahat2*udot2) - n_times*(udot1 - TwoSqrt3*ahat1) &
                        + 0.5_dp*nhat*(udot2 - TwoSqrt3*ahat2) + (sigma3*Omega3 - TwoSqrt3*sigma_times**2 - Sqrt3*sigma2**2) & 
                        +  Sqrt3*(nhat**2 + 2.0_dp*n_plus**2) + 1.0_dp/(TwoSqrt3)*(T_22 - T_33)

        sources(:,:,10) = -3.0_dp*H*sigma_times + n_plus*(TwoSqrt3*ahat1 - udot1) + TwoSqrt3*sigma_times*sigma_minus + sigma2*(Omega3 + Sqrt3*sigma3) &
                            - TwoSqrt3*n_times*n_plus + 1.0_dp/Sqrt3*T_23

        sources(:,:,11) = -3.0_dp*H*sigma2 + n_plus*(udot2 -TwoSqrt3*ahat2) + sigma2*(Sqrt3*sigma_minus - 3.0_dp*sigma_plus) &
                        + sigma_times*(Sqrt3*sigma3 - Omega3) - TwoSqrt3*nhat*n_plus + 1/Sqrt3*T_13

        sources(:,:,12) = -3.0_dp*H*sigma3 + 0.5_dp*n_times*(udot2 - TwoSqrt3*ahat2) - Omega3*(sigma_minus + Sqrt3*sigma_plus) - TwoSqrt3*sigma2*sigma_times &
                        - 0.5_dp*nhat*(udot1 - TwoSqrt3*ahat1) - TwoSqrt3*nhat*n_times + 1.0_dp/TwoSqrt3*udot1*(udot2 + Sqrt3*ahat2) &
                        +1.0_dp/TwoSqrt3*udot2*(udot1 +  Sqrt3*ahat1) + 1.0_dp/Sqrt3*T_12

        sources(:,:,13) = -H*(1.0_dp/Sqrt3*udot1 + ahat1) - 2.0_dp*sigma_plus*(1.0_dp/TwoSqrt3*udot1 + 2.0_dp*ahat1) + sigma3*(0.5_dp*udot2 + TwoSqrt3*ahat2) &
                        + Omega3*(1.0_dp/TwoSqrt3*udot2 - ahat2) - TwoSqrt3*n_times*sigma_minus - Sqrt3*nhat*sigma3 - TwoSqrt3*n_plus*sigma_times &
                        + 1.0_dp/Sqrt3*T_01

        sources(:,:,14) = -H*(1.0_dp/Sqrt3*udot2 + ahat2) + (sigma_plus + Sqrt3*sigma_minus)*(1.0_dp/TwoSqrt3*udot2 + 2.0_dp*ahat2) &
                        + sigma3*(0.5_dp*udot1 + TwoSqrt3*ahat1) - Omega3*(1.0_dp/TwoSqrt3*udot1 - ahat1) - nhat*(3.0_dp*sigma_plus - Sqrt3*sigma_minus) &
                        + Sqrt3*n_times*sigma3 +  TwoSqrt3*n_plus*sigma2 + 1.0_dp/Sqrt3*T_02


        sources(:,:,15) = -0.5_dp*H**2 + 1.0_dp/3.0_dp*udot1*(udot1 - TwoSqrt3*ahat1) + 1.0_dp/3.0_dp*udot2*(udot2 - TwoSqrt3*ahat2) &
                        - 5.0_dp/2.0_dp*(sigma_plus**2 + sigma_minus**2 + sigma2**2 + sigma3**2 + sigma_times**2) &
                        - 3.0_dp/2.0_dp*(ahat1**2 + ahat2**2) - 0.5_dp*(nhat**2 + n_times**2 + n_plus**2) &
                        - 1.0_dp/3.0_dp*T_00 - 1.0_dp/6.0_dp*(T_11 + T_22 + T_33)

        sources(:,:,16) = -nhat*(sigma_plus + Sqrt3*sigma_minus + H) - n_times*(Omega3 - Sqrt3*sigma3) + 1.0_dp/TwoSqrt3*udot1*(Omega3 - Sqrt3*sigma3) &
                        + 1.0_dp/TwoSqrt3*udot2*(-3.0_dp*sigma_plus + Sqrt3*sigma_minus)

        sources(:,:,17) = n_plus*(2.0_dp*sigma_plus - TwoSqrt3*sigma_minus - H) + TwoSqrt3*sigma2*nhat + TwoSqrt3*n_times*sigma_times - udot1*sigma_times &
                            + udot2*sigma2

        sources(:,:,18) = n_times*(2.0_dp*sigma_plus - H) + nhat*(Sqrt3*sigma3 + Omega3) - udot1*sigma_minus + 0.5_dp*udot2*(sigma3 + 1.0_dp/Sqrt3*Omega3)


        !---------------- Fluid Variables -----------------------!

        sources(:,:,19) = (TwoSqrt3*(1.0_dp + K)*ahat1*nu1)/(1.0_dp + K*nu_norm) + (TwoSqrt3*(1.0_dp + K)*ahat2*nu2)/(1.0_dp + K*nu_norm) - &
                    ((1.0_dp + K)*(H*(3.0_dp + nu_norm) + 2.0_dp*udot1*nu1 + 2.0_dp*udot2*nu2))/(1.0_dp + K*nu_norm) - &
                    (Sqrt3*(1.0_dp + K)*(nu_norm - nu1**2 - 2.0_dp*nu3**2)*sigma_minus)/(1.0_dp + K*nu_norm) - &
                    ((1.0_dp + K)*(nu_norm - 3.0_dp*nu1**2)*sigma_plus)/(1.0_dp + K*nu_norm) - &
                    (TwoSqrt3*(1.0_dp + K)*nu1*nu3*sigma2)/(1.0_dp + K*nu_norm) - &
                    (TwoSqrt3*(1.0_dp + K)*nu1*nu2*sigma3)/(1.0_dp + K*nu_norm) - &
                    (TwoSqrt3*(1.0_dp + K)*nu2*nu3*sigma_times)/(1.0_dp + K*nu_norm)

        sources(:,:,20) = ((-1.0_dp + 3.0_dp*K)*H*(-1.0_dp + nu_norm)*nu1)/(-1.0_dp + K*nu_norm) + udot1*(-1.0_dp + nu1**2) + &
                        Sqrt3*ahat1*(-nu_norm - ((1.0_dp - 2.0_dp*K + K*nu_norm)*nu1**2)/(-1.0_dp + K*nu_norm)) - Sqrt3*nhat*nu1*nu2 - &
                        (Sqrt3*ahat2*(1.0_dp - 2.0_dp*K + K*nu_norm)*nu1*nu2)/(-1.0_dp + K*nu_norm) + &
                        (Sqrt3*(-1.0_dp + K)*nu1*(nu_norm - nu1**2 - 2.0_dp*nu3**2)*sigma_minus)/(-1.0_dp + K*nu_norm) - &
                        (nu1*(2.0_dp + (1.0_dp - 3.0_dp*K)*nu_norm + 3.0_dp*(-1.0_dp + K)*nu1**2)*sigma_plus)/(-1.0_dp + K*nu_norm) + &
                        Sqrt3*(-nu_norm + nu1**2 + 2.0_dp*nu3**2)*n_times - &
                        (TwoSqrt3*(-1.0_dp + K*nu_norm - (-1.0_dp + K)*nu1**2)*nu3*sigma2)/(-1.0_dp + K*nu_norm) + &
                        (Sqrt3*(1.0_dp - K*nu_norm + 2.0_dp*(-1.0_dp + K)*nu1**2)*nu2*sigma3)/(-1.0_dp + K*nu_norm) + &
                        (TwoSqrt3*(-1.0_dp + K)*nu1*nu2*nu3*sigma_times)/(-1.0_dp + K*nu_norm) + &
                        nu2*(udot2*nu1 - TwoSqrt3*nu3*n_plus - Omega3)

        sources(:,:,21) = ((-1.0_dp + 3.0_dp*K)*H*(-1.0_dp + nu_norm)*nu2)/(-1.0_dp + K*nu_norm) - (Sqrt3*ahat1*(1.0_dp - 2.0_dp*K + K*nu_norm)*nu1*nu2)/(-1.0_dp + K*nu_norm) + &
                            udot2*(-1.0_dp + nu2**2) + Sqrt3*nhat*(-nu_norm + 2.0_dp*nu1**2 + nu2**2) + &
                            Sqrt3*ahat2*(-nu_norm - ((1.0_dp - 2.0_dp*K + K*nu_norm)*nu2**2)/(-1.0_dp + K*nu_norm)) + &
                            (Sqrt3*nu2*(1.0_dp + (1.0_dp - 2.0_dp*K)*nu_norm + (-1.0_dp + K)*nu1**2 + 2.0_dp*(-1.0_dp + K)*nu2**2)*sigma_minus)/(-1.0_dp + K*nu_norm) - &
                            ((-1.0_dp + nu_norm + 3.0_dp*(-1.0_dp + K)*nu1**2)*nu2*sigma_plus)/(-1.0_dp + K*nu_norm) + Sqrt3*nu1*nu2*n_times + &
                            (TwoSqrt3*(-1.0_dp + K)*nu1*nu2*nu3*sigma2)/(-1.0_dp + K*nu_norm) + &
                            (Sqrt3*nu1*(1.0_dp - K*nu_norm + 2.0_dp*(-1.0_dp + K)*nu2**2)*sigma3)/(-1.0_dp + K*nu_norm) - &
                            (TwoSqrt3*(-1.0_dp + K*nu_norm - (-1.0_dp + K)*nu2**2)*nu3*sigma_times)/(-1.0_dp + K*nu_norm) + &
                            nu1*(udot1*nu2 + TwoSqrt3*nu3*n_plus + Omega3)

        sources(:,:,22) = -((Sqrt3*ahat1*(1.0_dp - 2.0_dp*K + K*nu_norm)*nu1*nu3)/(-1.0_dp + K*nu_norm)) + Sqrt3*nhat*nu2*nu3 - &
                        (Sqrt3*ahat2*(1.0_dp - 2.0_dp*K + K*nu_norm)*nu2*nu3)/(-1.0_dp + K*nu_norm) + &
                        (((-1.0_dp + 3.0_dp*K)*H*(-1.0_dp + nu_norm) + udot1*(-1.0_dp + K*nu_norm)*nu1 + udot2*(-1.0_dp + K*nu_norm)*nu2)*nu3)/(-1.0_dp + K*nu_norm) - &
                        (Sqrt3*nu3*(1.0_dp + (1.0_dp - 2.0_dp*K)*nu_norm + (-1.0_dp + K)*nu1**2 + 2.0_dp*(-1.0_dp + K)*nu3**2)*sigma_minus)/(-1.0_dp + K*nu_norm) - &
                        ((-1.0_dp + nu_norm + 3.0_dp*(-1.0_dp + K)*nu1**2)*nu3*sigma_plus)/(-1.0_dp + K*nu_norm) - Sqrt3*nu1*nu3*n_times + &
                        (TwoSqrt3*(-1.0_dp + K)*nu1*nu3**2*sigma2)/(-1.0_dp + K*nu_norm) + &
                        (TwoSqrt3*(-1.0_dp + K)*nu1*nu2*nu3*sigma3)/(-1.0_dp + K*nu_norm) + &
                        (TwoSqrt3*(-1.0_dp + K)*nu2*nu3**2*sigma_times)/(-1.0_dp + K*nu_norm)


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
        real(dp) :: e11(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), e12(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    e13(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), e21(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    e22(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), e23(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    e33(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        
        ! Gravitational Variables
        real(dp) :: sigma_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), sigma_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    sigma_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), sigma3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    sigma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), n_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    n_times(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nhat(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    ahat1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), ahat2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    H(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        ! Fluid Variables
        real(dp) :: zeta(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), nu3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    nu_norm(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), K

        ! Gauge Variables
        real(dp) :: alpha(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    Omega3(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    udot1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    udot2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)


        ! Auxiliary Variables
        integer :: Nvar !, Nx, Ny, Ngz, i, j
        real(dp) :: dx, dy
        real(dp) :: char_speed_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: char_speed_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        
        ! Sources
        real(dp) :: sources(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)

        ! Define parameters for frequently used square roots etc.
        real(dp), parameter :: Sqrt3 = sqrt(3.0_dp), TwoSqrt3 = 2.0_dp*sqrt(3.0_dp)



        Ngz = cgrid%Ngz
        Nx = cgrid%Nx
        dx = cgrid%dx
        Ny = cgrid%Ny
        dy = cgrid%dy
        Nvar = this%Nvar
        
        ! Initialise time derivative
        dudt(:,:,:) = 0.0_dp

        ! Assign solution variables
        e11 = u(:,:,1)
        e12 = u(:,:,2)
        e13 = u(:,:,3)
        e21 = u(:,:,4)
        e22 = u(:,:,5)
        e23 = u(:,:,6)
        e33 = u(:,:,7)
        sigma_plus = u(:,:,8)
        sigma_minus = u(:,:,9)
        sigma_times = u(:,:,10)
        sigma2 = u(:,:,11)
        sigma3 = u(:,:,12)
        ahat1 = u(:,:,13)
        ahat2 = u(:,:,14)
        H = u(:,:,15)
        nhat = u(:,:,16)
        n_plus = u(:,:,17)
        n_times = u(:,:,18)
        zeta = u(:,:,19)
        nu1 = u(:,:,20)
        nu2 = u(:,:,21)
        nu3 = u(:,:,22)

        ! Auxiliary Fluid Variables
        nu_norm = nu1**2 + nu2**2 + nu3**2
        K = this%K

        ! Gauge Quantities 
        alpha = 1.0_dp
        Omega3 = 0.0_dp
        udot1 = 0.0_dp
        udot2 = 0.0_dp


        !#---------------------------------------
        !# Compute characteristic speeds
        !#---------------------------------------

        call compute_characteristic_speeds_x1(this,t,u,alpha,char_speed_x)

        call compute_characteristic_speeds_x2(this,t,u,alpha,char_speed_y)


        !#---------------------------------------
        !# Compute Source Terms
        !#---------------------------------------

        call compute_sources(this,t,u,sources)

        !#---------------------------------------
        !# Compute time derivatives
        !#--------------------------------------- 

        !---------------- Frame Coordinate Components -------------!

        ! e11
        dudt(1:Nx,1:Ny,1) = alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,1)

        ! e12
        dudt(1:Nx,1:Ny,2) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,2)

        ! e13
        dudt(1:Nx,1:Ny,3) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,3)

        ! e21
        dudt(1:Nx,1:Ny,4) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,4)

        ! e22
        dudt(1:Nx,1:Ny,5) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,5)

        ! e23
        dudt(1:Nx,1:Ny,6) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,6)

        ! e33
        dudt(1:Nx,1:Ny,7) =  alpha(1:Nx,1:Ny)*sources(1:Nx,1:Ny,7)

        !---------------- Gravitational Variables -----------------!

        ! Sigma_Plus
        dudt(1:Nx,1:Ny,8) = alpha(1:Nx,1:Ny)*( 1.0_dp/Sqrt3*e1(ahat1) - 1.0_dp/TwoSqrt3*e2(ahat2) - Sqrt3/2.0_dp*e2(nhat) &
                            -1.0_dp/3.0_dp*e1(udot1) + 1.0_dp/6.0_dp*e2(udot2) &
                            + sources(1:Nx,1:Ny,8))

        ! Sigma_Minus
        dudt(1:Nx,1:Ny,9) = alpha(1:Nx,1:Ny)*( -e1(n_times) -0.5_dp*e2(ahat2) + 0.5_dp*e2(nhat) + 1.0_dp/TwoSqrt3*e2(udot2) &
                            + sources(1:Nx,1:Ny,9))

        ! Sigma_Times
        dudt(1:Nx,1:Ny,10) = alpha(1:Nx,1:Ny)*( -e1(n_plus) + sources(1:Nx,1:Ny,10))

        ! Sigma2
        dudt(1:Nx,1:Ny,11) = alpha(1:Nx,1:Ny)*( e2(n_plus) + sources(1:Nx,1:Ny,11))

        ! Sigma3
        dudt(1:Nx,1:Ny,12) = alpha(1:Nx,1:Ny)*(-0.5_dp*e1(nhat) - 0.5_dp*e1(ahat2) -0.5_dp*e2(ahat1) + 0.5_dp*e2(n_times) &
                            + 1.0_dp/TwoSqrt3*e1(udot2) + 1.0_dp/TwoSqrt3*e2(udot1) + sources(1:Nx,1:Ny,12))

        ! ahat1
        dudt(1:Nx,1:Ny,13) = alpha(1:Nx,1:Ny)*(1.0_dp/Sqrt3*e1(H) + 1.0_dp/Sqrt3*e1(sigma_plus) - 0.5_dp*e2(sigma3) + 1.0_dp/TwoSqrt3*e2(Omega3) &
                            + sources(1:Nx,1:Ny,13))

        ! ahat2
        dudt(1:Nx,1:Ny,14) = alpha(1:Nx,1:Ny)*(-0.5_dp*e1(sigma3) - 1.0_dp/TwoSqrt3*e2(sigma_plus) - 0.5_dp*e2(sigma_minus) + 1.0_dp/Sqrt3*e2(H) &
                            -1.0_dp/TwoSqrt3*e1(Omega3) + sources(1:Nx,1:Ny,14))

        ! H
        dudt(1:Nx,1:Ny,15) = alpha(1:Nx,1:Ny)*(1.0_dp/Sqrt3*e1(ahat1) + 1.0_dp/Sqrt3*e2(ahat2) + 1.0_dp/3.0_dp*e1(udot1) + 1.0_dp/3.0_dp*e2(udot2) &
                            + sources(1:Nx,1:Ny,15))

        ! nhat
        dudt(1:Nx,1:Ny,16) = alpha(1:Nx,1:Ny)*(1.0_dp/TwoSqrt3*e1(Omega3) - 0.5_dp*e1(sigma3) - Sqrt3/2.0_dp*e2(sigma_plus) + 0.5_dp*e2(sigma_minus) &
                             + sources(1:Nx,1:Ny,16))

        ! n_plus
        dudt(1:Nx,1:Ny,17) = alpha(1:Nx,1:Ny)*(-e1(sigma_times) + e2(sigma2) + sources(1:Nx,1:Ny,17))

        ! n_times
        dudt(1:Nx,1:Ny,18) = alpha(1:Nx,1:Ny)*(-e1(sigma_minus) + 0.5_dp*e2(sigma3) + 1.0_dp/TwoSqrt3*e2(Omega3) + sources(1:Nx,1:Ny,18))


        !---------------- Fluid Variables -----------------------!

        ! Zeta
        dudt(1:Nx,1:Ny,19) = alpha(1:Nx,1:Ny)*( -((1.0_dp + K)*nu1(1:Nx,1:Ny))/(1.0_dp + K*nu_norm(1:Nx,1:Ny))*e1(zeta) &
                            - ((1.0_dp + K)*(1.0_dp + K*nu_norm(1:Nx,1:Ny) - 2.0_dp*K*nu1(1:Nx,1:Ny)**2))/((1.0_dp + K*nu_norm(1:Nx,1:Ny))**2)*e1(nu1)   & 
                            + (2.0_dp*K*(1.0_dp + K)*nu1(1:Nx,1:Ny)*nu2(1:Nx,1:Ny))/((1.0_dp + K*nu_norm(1:Nx,1:Ny))**2)*e1(nu2) &
                            + (2.0_dp*K*(1.0_dp + K)*nu1(1:Nx,1:Ny)*nu3(1:Nx,1:Ny))/((1.0_dp + K*nu_norm(1:Nx,1:Ny))**2)*e1(nu3) & 
                            - ((1.0_dp + K)*nu2(1:Nx,1:Ny))/(1.0_dp + K*nu_norm(1:Nx,1:Ny))*e2(zeta) &
                            + (2.0_dp*K*(1.0_dp + K)*nu1(1:Nx,1:Ny)*nu2(1:Nx,1:Ny))/((1.0_dp + K*nu_norm(1:Nx,1:Ny))**2)*e2(nu1) &
                            + ((1.0_dp + K)*(-1.0_dp + K*nu_norm(1:Nx,1:Ny) - 2.0_dp*K*(nu1(1:Nx,1:Ny)**2 + nu3(1:Nx,1:Ny)**2)))/((1.0_dp + K*nu_norm(1:Nx,1:Ny))**2)*e2(nu2) &
                            + (2.0_dp*K*(1.0_dp + K)*nu2(1:Nx,1:Ny)*nu3(1:Nx,1:Ny))/((1.0_dp + K*nu_norm(1:Nx,1:Ny))**2)*e2(nu3) &
                            + sources(1:Nx,1:Ny,19)) 

        ! nu1
        dudt(1:Nx,1:Ny,20) = alpha(1:Nx,1:Ny)*((K*(1.0_dp - nu_norm(1:Nx,1:Ny))*(1.0_dp - K*nu_norm(1:Nx,1:Ny) + (K -1.0_dp)*nu1(1:Nx,1:Ny)**2))/((1.0_dp + K)*(-1.0_dp + K*nu_norm(1:Nx,1:Ny)))*e1(zeta) & 
                            + (nu1(1:Nx,1:Ny)*(1.0_dp -3.0_dp*K +K*(1.0_dp + K)*nu_norm(1:Nx,1:Ny) - 2.0_dp*(K - 1.0_dp)*K*nu1(1:Nx,1:Ny)**2))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e1(nu1) &
                            + (2.0_dp*K*(-1.0_dp + K*nu_norm(1:Nx,1:Ny) - (K-1.0_dp)*nu1(1:Nx,1:Ny)**2)*nu2(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e1(nu2) & 
                            + (2.0_dp*K*(-1.0_dp + K*nu_norm(1:Nx,1:Ny) - (K -1.0_dp)*nu1(1:Nx,1:Ny)**2)*nu3(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e1(nu3) &
                            + ((K-1.0_dp)*K*(1.0_dp - nu_norm(1:Nx,1:Ny))*nu1(1:Nx,1:Ny)*nu2(1:Nx,1:Ny))/((1.0_dp + K)*(-1.0_dp + K*nu_norm(1:Nx,1:Ny)))*e2(zeta) & 
                            - ((-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2 + 2.0_dp*(-1.0_dp + K)*K*nu1(1:Nx,1:Ny)**2)*nu2(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e2(nu1) &
                            + (K*nu1(1:Nx,1:Ny)*((-1.0_dp + nu_norm(1:Nx,1:Ny))*(1.0_dp + K*nu_norm(1:Nx,1:Ny)) - 2.0_dp*(K-1.0_dp)*nu2(1:Nx,1:Ny)**2))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e2(nu2) &
                            - (2.0_dp*(K-1.0_dp)*K*nu1(1:Nx,1:Ny)*nu2(1:Nx,1:Ny)*nu3(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e2(nu3) &
                            + sources(1:Nx,1:Ny,20))

        ! nu2 
        dudt(1:Nx,1:Ny,21) = alpha(1:Nx,1:Ny)*( ((K-1.0_dp)*K*(1.0_dp-nu_norm(1:Nx,1:Ny))*nu1(1:Nx,1:Ny)*nu2(1:Nx,1:Ny))/((1.0_dp+K)*(-1.0_dp+K*nu_norm(1:Nx,1:Ny)))*e1(zeta) &
                            + (K*((-1.0_dp + nu_norm(1:Nx,1:Ny))*(1.0_dp + K*nu_norm(1:Nx,1:Ny)) - 2.0_dp*(K-1.0_dp)*nu1(1:Nx,1:Ny)**2)*nu2(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e1(nu1) &
                            - (nu1(1:Nx,1:Ny)*(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2 + 2.0_dp*(K-1.0_dp)*K*nu2(1:Nx,1:Ny)**2))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e1(nu2) &
                            - (2.0_dp*(K-1.0_dp)*K*nu1(1:Nx,1:Ny)*nu2(1:Nx,1:Ny)*nu3(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e1(nu3) &
                            + (K*(-1.0_dp + nu_norm(1:Nx,1:Ny))*(-1.0_dp + K*nu_norm(1:Nx,1:Ny) - (K-1.0_dp)*nu2(1:Nx,1:Ny)**2))/((1.0_dp + K)*(-1.0_dp + K*nu_norm(1:Nx,1:Ny)))*e2(zeta) &
                            + (2.0_dp*K*nu1(1:Nx,1:Ny)*(-1.0_dp + K*nu_norm(1:Nx,1:Ny) - (K-1.0_dp)*nu2(1:Nx,1:Ny)**2))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e2(nu1) &
                            + (nu2(1:Nx,1:Ny)*(1.0_dp - 3.0_dp*K + K*(1.0_dp + K)*nu_norm(1:Nx,1:Ny) - 2.0_dp*(K-1.0_dp)*K*nu2(1:Nx,1:Ny)**2))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e2(nu2) &
                            + (2.0_dp*K*(-1.0_dp + K*nu_norm(1:Nx,1:Ny) - (K-1.0_dp)*nu2(1:Nx,1:Ny)**2)*nu3(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e2(nu3) &  
                            + sources(1:Nx,1:Ny,21))

        ! nu3
        dudt(1:Nx,1:Ny,22) = alpha(1:Nx,1:Ny)*( ((K-1.0_dp)*K*(1.0_dp-nu_norm(1:Nx,1:Ny))*nu1(1:Nx,1:Ny)*nu3(1:Nx,1:Ny))/((1.0_dp + K)*(-1.0_dp + K*nu_norm(1:Nx,1:Ny)))*e1(zeta) &
                            + ((-1.0_dp - 3.0_dp*(K-1.0_dp)*nu_norm(1:Nx,1:Ny) + K*nu_norm(1:Nx,1:Ny)**2 + 2.0_dp*(K-1.0_dp)*(nu2(1:Nx,1:Ny)**2 + nu3(1:Nx,1:Ny)**2))*K*nu3(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e1(nu1) &
                            - (2.0_dp*(K-1.0_dp)*K*nu1(1:Nx,1:Ny)*nu2(1:Nx,1:Ny)*nu3(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e1(nu2) &
                            - (nu1(1:Nx,1:Ny)*(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2 + 2.0_dp*(K-1.0_dp)*K*nu3(1:Nx,1:Ny)**2))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e1(nu3) & 
                            + ((K-1.0_dp)*K*(1.0_dp - nu_norm(1:Nx,1:Ny))*nu2(1:Nx,1:Ny)*nu3(1:Nx,1:Ny))/((1.0_dp+K)*(-1.0_dp + K*nu_norm(1:Nx,1:Ny)))*e2(zeta) &
                            - (2.0_dp*(K-1.0_dp)*K*nu1(1:Nx,1:Ny)*nu2(1:Nx,1:Ny)*nu3(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e2(nu1) &
                            + (K*((-1.0_dp + nu_norm(1:Nx,1:Ny))*(1.0_dp + K*nu_norm(1:Nx,1:Ny)) -2.0_dp*(K-1.0_dp)*nu2(1:Nx,1:Ny)**2)*nu3(1:Nx,1:Ny))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e2(nu2) &
                            - (nu2(1:Nx,1:Ny)*(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2 + 2.0_dp*(K-1.0_dp)*K*nu3(1:Nx,1:Ny)**2))/(-1.0_dp + K**2*nu_norm(1:Nx,1:Ny)**2)*e2(nu3) & 
                            + sources(1:Nx,1:Ny,22))


        ! --------- Vacuum Test ---------
        ! dudt(1:Nx,1:Ny,19) = 0.0_dp
        ! dudt(1:Nx,1:Ny,20) = 0.0_dp
        ! dudt(1:Nx,1:Ny,21) = 0.0_dp
        ! dudt(1:Nx,1:Ny,22) = 0.0_dp



        contains

        !--------- Frame Derivative Functions ------------------!
        function e1(f) result(df)
            real(dp), intent(in) :: f(1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz)
            real(dp) :: df1(1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz), df2(1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz), &
                         df(1:Nx, 1:Ny)

            df1 = FD_C4_fun(dx,Nx,Ngz,1,f)
            df2 = FD_C4_fun(dy,Nx,Ngz,2,f)

            df = e11(1:Nx,1:Ny)*df1(1:Nx,1:Ny) + e12(1:Nx,1:Ny)*df2(1:Nx,1:Ny)
            ! df = 0.0_dp
        end function e1

        function e2(f) result(df)
            real(dp), intent(in) :: f(1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz)
            real(dp) :: df1(1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz), df2(1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz), &
                         df(1:Nx, 1:Ny)

            df1 = FD_C4_fun(dx,Nx,Ngz,1,f)
            df2 = FD_C4_fun(dy,Nx,Ngz,2,f)

            df = e21(1:Nx,1:Ny)*df1(1:Nx,1:Ny) + e22(1:Nx,1:Ny)*df2(1:Nx,1:Ny)
            ! df = 0.0_dp
        end function e2

            
    end subroutine einstein_euler_compute_rhs



end module einstein_euler_mod