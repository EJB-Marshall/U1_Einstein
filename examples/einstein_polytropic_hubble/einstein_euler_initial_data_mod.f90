module einstein_euler_initial_data_mod
    use real_type_mod, only: dp
    use read_parameters_mod
    use patch_mod
    use diff_op_mod
    implicit none

    contains

    subroutine initialise_einstein_euler_data(patches)
        implicit none
        type(patch) :: patches
        ! real(dp) :: xc, yc
        integer :: i, j, iter, iter_max, inner_iter, i_in, j_in
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: psi(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), psi0(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz) ! Conformal Factor
        real(dp) :: f(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), S1(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), S2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), S1_1(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), S1_2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz) 
        real(dp), allocatable :: e11(:,:), e12(:,:), e13(:,:), e21(:,:), e22(:,:), e23(:,:), e33(:,:)
        real(dp), allocatable :: sigma_plus(:,:), sigma_minus(:,:), sigma_times(:,:), sigma2(:,:), sigma3(:,:)
        real(dp), allocatable :: ahat1(:,:), ahat2(:,:), H(:,:), nhat(:,:), n_plus(:,:), n_times(:,:)
        real(dp), allocatable :: nu1(:,:), nu2(:,:), nu3(:,:), Z_plus(:,:), Z_minus(:,:), Z_2(:,:), Z_3(:,:), rho(:,:)
        real(dp), allocatable :: T_00(:,:), T_01(:,:), T_02(:,:), T_03(:,:), pressure(:,:), Gamma2(:,:), nu_norm(:,:) ! Stress-energy tensor with both indices up!
        real(dp), allocatable :: alpha(:,:), udot1(:,:), udot2(:,:)
        real(dp) :: dx,dy, K, n, a1, a2, a3, a4, a5, b1, b2, b3, a, eps, tol, omega
        real(dp) :: lap_psi, denom, lap_dpsi,Jdpsi, inner_tol,inner_res(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: res(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), df(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), dpsi(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), dpsi0(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)


        dx = patches%cgrid%dx
        dy = patches%cgrid%dy
        K = aux1
        n = aux2

        ! Allocate shape of initial data
        allocate(e11, e12, e13, e21, e22, e23, e33,&
                sigma_plus, sigma_minus, sigma_times, sigma2, sigma3, &
                ahat1, ahat2, H, nhat, n_plus, n_times, Z_minus, Z_plus, Z_2, Z_3, &
                rho, nu1, nu2, nu3, T_00, T_01, T_02, T_03, alpha, udot1, udot2, pressure, nu_norm, Gamma2,  mold=psi)

        !-----------------------------------------------
        ! Specify Initial Data Using Conformal Method
        !-----------------------------------------------

        
        ! Perturbation Parameters
        a = 1.0_dp
        eps = 1e-2_dp
        ! eps = aux3 ! Used for parameter search runs
        print *, "eps = ", eps
        a1 = a
        a2 = a
        a3 = a
        a4 = a
        a5 = a
        b1 = eps
        b2 = eps
        b3 = eps
        
        
        ! Set initial values for n, sigma, H, zeta, nu^{A}

        !------------------- Initial Data for Spatially Homogeneous Perturbations -----------------------
        ! H = a1
        H = 1.0_dp/3.0_dp*exp(-t0) ! CMC Slicing 3*H = exp(-t)
        ! H = 1.0_dp/(3.0_dp*t0) ! CMC Slicing 3*H = 1/t
        ! rho = 3.0_dp*a1**2 + b1*sin(patches%cgrid%coordinates_x)*sin(patches%cgrid%coordinates_y) 
        rho = 3.0_dp*H**2 + eps*sin(patches%cgrid%coordinates_x)*sin(patches%cgrid%coordinates_y) 
        T_00 = rho
        Z_plus = b1
        Z_minus = b2*sin(patches%cgrid%coordinates_x) 
        ! Z_minus = b2*sin(patches%cgrid%coordinates_x) + b2*sin(patches%cgrid%coordinates_y) ! Non-zero tilt ID
        Z_2 = b3*sin(patches%cgrid%coordinates_y)
        ! Z_plus = 0.0_dp
        ! Z_minus = 0.0_dp
        ! Z_2 = 0.0_dp
        Z_3 = 0.0_dp
        sigma_plus = 0.0_dp
        sigma_minus = 0.0_dp
        sigma_times = 0.0_dp
        sigma2 = 0.0_dp
        sigma3 = 0.0_dp
        nhat = 0.0_dp
        n_plus = 0.0_dp
        n_times = 0.0_dp
        nu1 = 0.0_dp
        nu2 = 0.0_dp
        nu3 = 0.0_dp
        T_01 = 0.0_dp
        T_02 = 0.0_dp
        T_03 = 0.0_dp


        !------------------- Gaussian Density Perturbation -----------------------
        ! H = a1
        ! H = 1.0_dp/3.0_dp*exp(-t0) ! CMC Slicing 3*H = exp(-t)
        ! ! H = 1.0_dp/(3.0_dp*t0) ! CMC Slicing 3*H = 1/t
        ! ! rho = 3.0_dp*a1**2 + b1*sin(patches%cgrid%coordinates_x)*sin(patches%cgrid%coordinates_y) 
        ! ! rho = 3.0_dp*H**2 + eps*sin(patches%cgrid%coordinates_x)*sin(patches%cgrid%coordinates_y) 
        ! !### Load rho from text file:
        ! open(unit=2,file="rho_init.bin",access="stream",status="old",action="read")
        ! read(2) rho(1:Nx,1:Ny)
        ! close(2)
        ! ! Update ghost points for rho
        ! rho(Nx+1:Nx+Ngz,:) = rho(1:Ngz,:)
        ! rho(:,Ny+1:Ny+Ngz) = rho(:,1:Ngz)
        ! rho(1-Ngz:0,:)     = rho(Nx-Ngz+1:Nx,:)
        ! rho(:,1-Ngz:0)     = rho(:,Ny-Ngz+1:Ny)
        ! T_00 = rho
        ! Z_plus = b1
        ! Z_minus = b2*sin(patches%cgrid%coordinates_x) 
        ! ! Z_minus = b2*sin(patches%cgrid%coordinates_x) + b2*sin(patches%cgrid%coordinates_y) ! Non-zero tilt ID
        ! Z_2 = b3*sin(patches%cgrid%coordinates_y)
        ! ! Z_plus = 0.0_dp
        ! ! Z_minus = 0.0_dp
        ! ! Z_2 = 0.0_dp
        ! Z_3 = 0.0_dp
        ! sigma_plus = 0.0_dp
        ! sigma_minus = 0.0_dp
        ! sigma_times = 0.0_dp
        ! sigma2 = 0.0_dp
        ! sigma3 = 0.0_dp
        ! nhat = 0.0_dp
        ! n_plus = 0.0_dp
        ! n_times = 0.0_dp
        ! nu1 = 0.0_dp
        ! nu2 = 0.0_dp
        ! nu3 = 0.0_dp
        ! T_01 = 0.0_dp
        ! T_02 = 0.0_dp
        ! T_03 = 0.0_dp


        !----------- Vacuum Test Initial Data -------------
        ! H = 1.0_dp/3.0_dp*exp(-t0) ! CMC Slicing 3*H = exp(-t)
        ! ! H = 1.0_dp/(3.0_dp*t0) ! CMC Slicing 3*H = 1/t
        ! rho = 0.0_dp
        ! T_00 = 0.0_dp
        ! Z_plus = 1.0_dp
        ! Z_minus = 1.0_dp + b2*sin(patches%cgrid%coordinates_x)
        ! Z_2 = 1.0_dp + b3*sin(patches%cgrid%coordinates_y)
        ! ! Z_2 = 0.0_dp ! Polarised U(1) Symmetry
        ! Z_3 = 0.0_dp
        ! sigma_plus = 0.0_dp
        ! sigma_minus = 0.0_dp
        ! sigma_times = 0.0_dp
        ! sigma2 = 0.0_dp
        ! sigma3 = 0.0_dp
        ! nhat = 0.0_dp
        ! n_plus = 0.0_dp
        ! n_times = 0.0_dp
        ! nu1 = 0.0_dp
        ! nu2 = 0.0_dp
        ! nu3 = 0.0_dp


         !----------- Garfinkle-Pretorius Initial Data -------------
        ! H = 1.0_dp/3.0_dp*exp(-t0) ! CMC Slicing 3*H = exp(-t)
        ! ! H = 1.0_dp/(3.0_dp*t0) ! CMC Slicing 3*H = 1/t
        ! rho = 0.0_dp
        ! T_00 = 0.0_dp
        ! Z_plus = -0.5_dp*(-0.15_dp + 0.01_dp*cos(patches%cgrid%coordinates_y + 0.25_dp))
        ! Z_minus = 2.0_dp*sqrt(3.0_dp)*(0.08_dp + 0.05_dp*cos(patches%cgrid%coordinates_x + 0.15_dp))
        ! Z_2 = sqrt(3.0_dp)*0.03_dp
        ! Z_3 = sqrt(3.0_dp)*0.05_dp
        ! ! Z_2 = 0.0_dp ! Polarised U(1) Symmetry
        ! sigma_plus = 0.0_dp
        ! sigma_minus = 0.0_dp
        ! sigma_times = 0.0_dp
        ! sigma2 = 0.0_dp
        ! sigma3 = 0.0_dp
        ! nhat = 0.0_dp
        ! n_plus = 0.0_dp
        ! n_times = 0.0_dp
        ! nu1 = 0.0_dp
        ! nu2 = 0.0_dp
        ! nu3 = 0.0_dp


        ! ! Initial guess for psi:
        psi = 1.0_dp
        psi0 = 1.0_dp
        tol = 1e-10_dp
        iter_max = 10000
        iter = 0
        inner_iter = 0
        omega = 1.8_dp ! Parameter for successive-over-relaxation

        ! Source Terms
        ! S1 = -(0.25_dp*(T_00) - 3.0_dp/4.0_dp*H**2) 
        ! S2 = -(3.0_dp/4.0_dp*(Z_plus**2 + Z_minus**2 + Z_2**2 + Z_3**2))

        ! Source Term with Conformally Re-scaled T_00 = psi^(-6)\tilde{T}_{00}
        S1_1 = 3.0_dp/4.0_dp*H**2
        S1_2 = -0.25_dp*(T_00)
        S2 = -3.0_dp/4.0_dp*(Z_plus**2 + Z_minus**2 + Z_2**2 + Z_3**2)

        !--------------------------------------------------------
        ! SOR CODE CURRENTLY ASSUMES SQUARE GRID (i.e. dx=dy)!
        !--------------------------------------------------------
        
        do while (iter < iter_max)
            iter = iter + 1
            psi0 = psi
            ! f = psi0**(5)*S1 + psi0**(-7)*S2 ! Source Term without rescaled T_00

            f = psi0**(5)*S1_1 + psi0**(-1)*S1_2 + psi0**(-7)*S2 ! Source Term *with* conformally rescaled T_00

            

            !---------------- Newton Iteration --------------
            do j = 1,Ny
                 do i = 1,Nx

                    ! 2nd Order FD Laplacian
                    ! lap_psi = (psi0(i+1,j) + psi0(i-1,j) - 2.0_dp*psi0(i,j))/dx**2 &
                    !         + (psi0(i,j+1) + psi0(i,j-1) - 2.0_dp*psi0(i,j))/dy**2

                    ! ! 4th Order FD Laplacian
                    lap_psi = (-psi0(i-2,j) + 16.0_dp*psi0(i-1,j) - 30.0_dp*psi0(i,j) + 16.0_dp*psi0(i+1,j) -psi0(i+2,j))/(12.0_dp*dx**2) &
                            + (-psi0(i,j-2) + 16.0_dp*psi0(i,j-1) - 30.0_dp*psi0(i,j) + 16.0_dp*psi0(i,j+1) -psi0(i,j+2))/(12.0_dp*dy**2)


                    res(i,j) = lap_psi - f(i,j)
                end do
            end do

            dpsi = 0.0_dp

            do while (inner_iter < 10000) ! Inner relaxation sweeps
                inner_iter = inner_iter + 1
                do j_in = 1, Ny
                    do i_in = 1, Nx

                        !----------- 2nd Order FD SOR Update -----------------
                        ! denom = -4.0_dp - dx**2*5*psi0(i_in,j_in)**(4)*S1(i_in,j_in) + dx**2*7.0_dp*psi0(i_in,j_in)**(-8)*S2(i_in,j_in) ! Linearised w/ non-rescaled T00

                        ! denom = -4.0_dp - dx**2*5*psi0(i_in,j_in)**(4)*S1_1(i_in,j_in) + dx**2*psi0(i_in,j_in)**(-2)*S1_2(i_in,j_in) + dx**2*7.0_dp*psi0(i_in,j_in)**(-8)*S2(i_in,j_in) ! Linearised w/ Rescaled T00

                        ! dpsi(i_in,j_in) = (1.0_dp - omega)*dpsi(i_in,j_in) + omega*( res(i_in,j_in)*dx**2 - (dpsi(i_in+1,j_in) + dpsi(i_in-1,j_in) &
                        !                 + dpsi(i_in,j_in+1) + dpsi(i_in,j_in-1)) )/ denom


                        !----------- 4th Order FD SOR Update -----------------
                        ! denom = -5.0_dp - dx**2*5*psi0(i_in,j_in)**(4)*S1(i_in,j_in) + dx**2*7.0_dp*psi0(i_in,j_in)**(-8)*S2(i_in,j_in) ! Linearised w/ non-rescaled T00

                        denom = -5.0_dp - dx**(2)*5*psi0(i_in,j_in)**(4)*S1_1(i_in,j_in) + dx**(2)*psi0(i_in,j_in)**(-2)*S1_2(i_in,j_in) + dx**(2)*7.0_dp*psi0(i_in,j_in)**(-8)*S2(i_in,j_in) ! Linearised w/ Rescaled T00

                        dpsi(i_in,j_in) = (1.0_dp - omega)*dpsi(i_in,j_in) + omega*( res(i_in,j_in)*dx**2 - (1.0_dp/12.0_dp)*(-dpsi(i_in-2,j_in) &
                                        + 16.0_dp*dpsi(i_in-1,j_in) + 16.0_dp*dpsi(i_in+1,j_in) -dpsi(i_in+2,j_in)  -dpsi(i_in,j_in-2) + 16.0_dp*dpsi(i_in,j_in-1) &
                                        + 16.0_dp*dpsi(i_in,j_in+1) -dpsi(i_in,j_in+2)) )/ denom
                        
                    end do
                end do
                
                ! Apply BCs to linearised iterate
                dpsi(Nx+1:Nx+Ngz,:) = dpsi(1:Ngz,:)
                dpsi(:,Ny+1:Ny+Ngz) = dpsi(:,1:Ngz)
                dpsi(1-Ngz:0,:)     = dpsi(Nx-Ngz+1:Nx,:)
                dpsi(:,1-Ngz:0)     = dpsi(:,Ny-Ngz+1:Ny)

                do j_in = 1, Ny
                    do i_in = 1, Nx

                        ! ! 2nd Order FD Laplacian
                        ! lap_dpsi = (dpsi(i_in+1,j_in)+dpsi(i_in-1,j_in)-2.0_dp*dpsi(i_in,j_in))/dx**2 &
                        !                 + (dpsi(i_in,j_in+1)+dpsi(i_in,j_in-1)-2.0_dp*dpsi(i_in,j_in))/dy**2
                        
                        ! ! 4th Order FD Laplacian
                        lap_dpsi = (-dpsi(i_in-2,j_in) + 16.0_dp*dpsi(i_in-1,j_in) - 30.0_dp*dpsi(i_in,j_in) + 16.0_dp*dpsi(i_in+1,j_in) -dpsi(i_in+2,j_in))/(12.0_dp*dx**2) &
                            + (-dpsi(i_in,j_in-2) + 16.0_dp*dpsi(i_in,j_in-1) - 30.0_dp*dpsi(i_in,j_in) + 16.0_dp*dpsi(i_in,j_in+1) -dpsi(i_in,j_in+2))/(12.0_dp*dy**2)

                        ! Jdpsi = lap_dpsi - 5.0_dp*S1(i_in,j_in)*psi0(i_in,j_in)**4*dpsi(i_in,j_in) + 7.0_dp*S2(i_in,j_in)*psi0(i_in,j_in)**(-8)*dpsi(i_in,j_in) ! T_00 *NOT* rescaled

                        Jdpsi = lap_dpsi - 5.0_dp*S1_1(i_in,j_in)*psi0(i_in,j_in)**4*dpsi(i_in,j_in) + psi0(i_in,j_in)**(-2)*S1_2(i_in,j_in)*dpsi(i_in,j_in)  + 7.0_dp*S2(i_in,j_in)*psi0(i_in,j_in)**(-8)*dpsi(i_in,j_in) ! T00  *conformally rescaled*!

                        inner_res(i_in,j_in) = Jdpsi - res(i_in,j_in)

                    end do
                end do

                 if (maxval(abs(inner_res)) < 1e-10_dp) then
                    ! print *, maxval(abs(inner_res))
                    exit
                end if
            end do
            inner_iter = 0
            psi = psi0 - dpsi

            !### Apply BCs to new iterate
            ! Right Boundaries
            psi(Nx+1:Nx+Ngz,:) = psi(1:Ngz,:)
            psi(:,Ny+1:Ny+Ngz) = psi(:,1:Ngz)

            ! Left Boundaries
            psi(1-Ngz:0,:) = psi(Nx-Ngz+1:Nx,:)
            psi(:,1-Ngz:0) = psi(:,Ny-Ngz+1:Ny)
            
            ! Check if max iterations reached
            if (maxval(abs(res)) < tol) then
                print *, "Initial Data converged in ", iter, " iterations"
                print *, "Final Hamiltonian residual was ", maxval(abs(res))
                exit
            end if

        end do

        if (iter == iter_max) then
            print *, "WARNING: Max iterations reached without convergence"
            print *, "Final residual was ", maxval(abs(res))
        end if

        ! Compute frame coefficient and ahat
        e11 = psi**(-2)
        e22 = psi**(-2)
        e33 = psi**(-2)

        ahat1 = (-2.0_dp/sqrt(3.0_dp))*psi**(-3)*FD_C4_fun(dx,Nx,Ngz,1,psi)
        ahat2 = (-2.0_dp/sqrt(3.0_dp))*psi**(-3)*FD_C4_fun(dy,Nx,Ngz,2,psi)
        sigma_plus = psi**(-6)*Z_plus
        sigma_minus = psi**(-6)*Z_minus
        sigma2 = psi**(-6)*Z_2
        sigma3 = psi**(-6)*Z_3

        print *, maxval(abs(-2.0_dp*e11*FD_C4_fun(dx,Nx,Ngz,1,sigma_plus) + sqrt(3.0_dp)*e22*FD_C4_fun(dx,Nx,Ngz,2,sigma3) - 2.0_dp*e11*FD_C4_fun(dx,Nx,Ngz,1,H) &
                + 6.0_dp*sqrt(3.0_dp)*sigma_plus*ahat1 - 9.0_dp*sigma3*ahat2 &
                + 6.0_dp*n_times*sigma_minus + 3.0_dp*nhat*sigma3 + 6.0_dp*n_plus*sigma_times ))

        ! print *, maxval(abs(-2.0_dp*e11*FD_C4_fun(dx,Nx,Ngz,1,sigma_plus) + sqrt(3.0_dp)*e22*FD_C4_fun(dx,Nx,Ngz,2,sigma3) - 2.0_dp*e11*FD_C4_fun(dx,Nx,Ngz,1,H) &
        !         + 6.0_dp*sqrt(3.0_dp)*sigma_plus*ahat1  ))

        ! de Sitter Exact Solution:
        ! e11 = 0.0_dp
        ! e22 = 0.0_dp
        ! e33 = 0.0_dp
        ! H = sqrt(lmbda/3.0_dp)
        ! sigma_plus = 0.0_dp
        ! sigma_minus = 0.0_dp
        ! sigma_times = 0.0_dp
        ! sigma2 = 0.0_dp
        ! sigma3 = 0.0_dp
        ! ahat1 = 0.0_dp
        ! ahat2 = 0.0_dp
        ! nhat = 0.0_dp
        ! n_plus = 0.0_dp
        ! n_times = 0.0_dp
        ! nu1 = 0.0_dp
        ! nu2 = 0.0_dp
        ! nu3 = 0.0_dp
        ! zeta = 0.0_dp


        ! FLRW Dust Exact Solution:
        ! e11 = 0.0_dp
        ! e22 = 0.0_dp
        ! e33 = 0.0_dp
        ! H = 2.0_dp/3.0_dp
        ! sigma_plus = 0.0_dp
        ! sigma_minus = 0.0_dp
        ! sigma_times = 0.0_dp
        ! sigma2 = 0.0_dp
        ! sigma3 = 0.0_dp
        ! ahat1 = 0.0_dp
        ! ahat2 = 0.0_dp
        ! nhat = 0.0_dp
        ! n_plus = 0.0_dp
        ! n_times = 0.0_dp
        ! T_00 = 4.0_dp/3.0_dp
        ! T_01 = 0.0_dp
        ! T_02 = 0.0_dp
        ! T_03 = 0.0_dp


        ! Kasner Exact Solution:
        ! e11 = 0.0_dp
        ! e22 = 0.0_dp
        ! e33 = 0.0_dp
        ! H = 1.0_dp
        ! sigma_plus = 1.0_dp/3.0_dp
        ! sigma_minus = sqrt(8.0_dp)/3.0_dp
        ! sigma_times = 0.0_dp
        ! sigma2 = 0.0_dp
        ! sigma3 = 0.0_dp
        ! ahat1 = 0.0_dp
        ! ahat2 = 0.0_dp
        ! nhat = 0.0_dp
        ! n_plus = 0.0_dp
        ! n_times = 0.0_dp
        ! nu1 = 0.0_dp
        ! nu2 = 0.0_dp
        ! nu3 = 0.0_dp
        ! zeta = 0.0_dp

        ! Compute *Physical* Fluid Variable:
        ! rho = psi**(-6)*T_00 ! For conformally re-scaled initial matter distribution
        T_00 = psi**(-6)*T_00
        nu_norm = nu1**2 + nu2**2 + nu3**2
        Gamma2 = 1.0_dp/(1.0_dp - nu_norm)
        pressure = K*rho**((1.0_dp + n)/n)
        T_01 = Gamma2*(rho + pressure)*nu1
        T_02 = Gamma2*(rho + pressure)*nu2
        T_03 = Gamma2*(rho + pressure)*nu3

        ! Non-zero tilt example ID:
        ! T_02 = -psi**(-8)*sqrt(3.0_dp)*eps*cos(patches%cgrid%coordinates_y) ! Minus sign since the constraint uses T_{02} but we evolve T^{02}


        ! Set initial gauge values:
        alpha = 1.0_dp
        udot1 = 0.0_dp
        udot2 = 0.0_dp


        ! Save *Hubble Normalised* variables to patch
        patches%tl_current%soln(:,:,1) = e11/H !E11
        patches%tl_current%soln(:,:,2) = 0.0_dp !E12
        patches%tl_current%soln(:,:,3) = 0.0_dp !E13
        patches%tl_current%soln(:,:,4) = 0.0_dp !E21
        patches%tl_current%soln(:,:,5) = e22/H !E22
        patches%tl_current%soln(:,:,6) = 0.0_dp !E23
        patches%tl_current%soln(:,:,7) = e33/H !E33
        patches%tl_current%soln(:,:,8) = sigma_plus/H !Sigma_plus
        patches%tl_current%soln(:,:,9) = sigma_minus/H !Sigma_minus
        patches%tl_current%soln(:,:,10) = sigma_times/H !Sigma_times
        patches%tl_current%soln(:,:,11) = sigma2/H !Sigma2
        patches%tl_current%soln(:,:,12) = sigma3/H !Sigma3
        patches%tl_current%soln(:,:,13) = ahat1/H !Ahat1
        patches%tl_current%soln(:,:,14) = ahat2/H !Ahat2
        patches%tl_current%soln(:,:,15) = nhat/H !nhat
        patches%tl_current%soln(:,:,16) = n_plus/H !n_plus
        patches%tl_current%soln(:,:,17) = n_times/H !n_times
        patches%tl_current%soln(:,:,18) = T_00/(3.0_dp*H**2) ! \tilde{T}^{00}
        patches%tl_current%soln(:,:,19) = T_01/(3.0_dp*H**2)  ! \tilde{T}^{01}
        patches%tl_current%soln(:,:,20) = T_02/(3.0_dp*H**2)  ! \tidle{T}^{02}
        patches%tl_current%soln(:,:,21) = T_03/(3.0_dp*H**2)  ! \tilde{T}^{03}
        patches%tl_current%soln(:,:,22) = 0.0_dp ! Lapse



       call  patches%system%apply_BCs(patches%cgrid,patches%tl_current%soln)


    end subroutine



end module einstein_euler_initial_data_mod