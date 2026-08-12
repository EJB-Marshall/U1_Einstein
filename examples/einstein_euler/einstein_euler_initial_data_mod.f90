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
        real(dp) :: xc, yc
        integer :: i, j, iter, iter_max, inner_iter, i_in, j_in
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: psi(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), psi0(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz) ! Conformal Factor
        real(dp) :: f(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), S1(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), S2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz) 
        real(dp), allocatable :: e11(:,:), e12(:,:), e13(:,:), e21(:,:), e22(:,:), e23(:,:), e33(:,:)
        real(dp), allocatable :: sigma_plus(:,:), sigma_minus(:,:), sigma_times(:,:), sigma2(:,:), sigma3(:,:)
        real(dp), allocatable :: ahat1(:,:), ahat2(:,:), H(:,:), nhat(:,:), n_plus(:,:), n_times(:,:)
        real(dp), allocatable :: zeta(:,:), nu1(:,:), nu2(:,:), nu3(:,:), Z_plus(:,:), Z_minus(:,:), Z_2(:,:), rho(:,:)
        real(dp) :: dx,dy, K, lmbda, a1, a2, a3, a4, a5, b1, b2, b3, a, eps, tol, omega
        real(dp) :: x0, y0, x1, y1, width ! Gaussian parameters
        real(dp) :: lap_psi, denom, lap_dpsi,Jdpsi, inner_tol,inner_res(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: res(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), df(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), dpsi(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), dpsi0(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)


        dx = patches%cgrid%dx
        dy = patches%cgrid%dy
        K = aux1
        lmbda = aux2

        ! Allocate shape of initial data
        allocate(e11, e12, e13, e21, e22, e23, e33,&
                sigma_plus, sigma_minus, sigma_times, sigma2, sigma3, &
                ahat1, ahat2, H, nhat, n_plus, n_times, zeta, nu1, &
                nu2, nu3, Z_minus, Z_plus, Z_2, rho, mold=psi)

        !-----------------------------------------------
        ! Specify Initial Data Using Conformal Method
        !-----------------------------------------------

        
        ! Perturbation Parameters
        a = 1.0_dp
        eps = 0.5_dp
        ! eps = aux3 ! Used for parameter search runs
        ! print *, "eps = ", aux3
        a1 = a
        a2 = a
        a3 = a
        a4 = a
        a5 = a
        b1 = eps
        b2 = eps
        b3 = eps
        
        
        ! Set initial values for n, sigma, H, zeta, nu^{A}

        !------------------- Initial Data for Turbulence and Norm Inflation tests -----------------------
        H = a1 
        rho = a2 + b1*sin(patches%cgrid%coordinates_x)*sin(patches%cgrid%coordinates_y) 
        zeta = log(rho)
        Z_plus = a3
        Z_minus = a4 + b2*sin(patches%cgrid%coordinates_x)
        Z_2 = a5 + b3*sin(patches%cgrid%coordinates_y)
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


        !----------- Alternative Initial Data -------------

        !### Load rho from text file:
        ! open(unit=2,file="rho_init.bin",access="stream",status="old",action="read")
        ! read(2) rho(1:Nx,1:Ny)
        ! close(2)
        ! ! Update ghost points for rho
        ! rho(Nx+1:Nx+Ngz,:) = rho(1:Ngz,:)
        ! rho(:,Ny+1:Ny+Ngz) = rho(:,1:Ngz)
        ! rho(1-Ngz:0,:)     = rho(Nx-Ngz+1:Nx,:)
        ! rho(:,1-Ngz:0)     = rho(:,Ny-Ngz+1:Ny)
        ! ! print *, maxval(rho)
        ! ! print *, minval(rho)



        ! ! rho = a2 + b1*sin(patches%cgrid%coordinates_x)
        ! ! rho = a2 + 0.25_dp*sin(patches%cgrid%coordinates_x)*cos(2.0_dp*patches%cgrid%coordinates_y) - 0.5_dp*sin(0.5_dp*patches%cgrid%coordinates_x)
        ! ! rho = 1.0_dp + 0.05_dp*exp(-((patches%cgrid%coordinates_x-x0)/(width))**2 - ((patches%cgrid%coordinates_y-y0)/(width))**2) - 0.05_dp*exp(-((patches%cgrid%coordinates_x-x1)/(width))**2 - ((patches%cgrid%coordinates_y-y1)/(width))**2)
        ! ! rho = a2                                 ! background/mean density
        ! Z_minus = a4 + 0.0_dp*sin(patches%cgrid%coordinates_x)
        ! Z_2 = a5 + 0.0_dp*sin(patches%cgrid%coordinates_y)
        ! ! x0 = 3.0_dp*pi/2.0_dp
        ! ! y0 = 3.0_dp*pi/2.0_dp
        ! ! x1 = pi/2.0_dp
        ! ! y1 = pi/2.0_dp
        ! ! width = 0.5_dp
        ! zeta = log(rho)
        ! print *, maxval(rho)



        !----------- Vacuum Test Initial Data -------------
        ! H = a1 
        ! zeta = 0.0_dp
        ! Z_plus = 1.0_dp
        ! Z_minus = 1.0_dp + b2*sin(patches%cgrid%coordinates_x)
        ! Z_2 = 1.0_dp + b3*sin(patches%cgrid%coordinates_y)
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
        tol = 1e-9_dp
        iter_max = 10000
        iter = 0
        inner_iter = 0
        omega = 1.5_dp ! Parameter for successive-over-relaxation
        S1 = -(0.25_dp*(lmbda + exp(zeta)) - 3.0_dp/4.0_dp*H**2) 
        S2 = -(3.0_dp/4.0_dp*(Z_plus**2 + Z_minus**2 + Z_2**2))

        !--------------------------------------------------------
        ! SOR CODE CURRENTLY ASSUMES SQUARE GRID (i.e. dx=dy)!
        !--------------------------------------------------------
        
        do while (iter < iter_max)
            iter = iter + 1
            psi0 = psi
            f = psi0**(5)*S1 + psi0**(-7)*S2 ! Source Term

            !---------------- Newton Iteration --------------
            do j = 1,Ny
                 do i = 1,Nx

                    ! 2nd Order FD Laplacian
                    ! lap_psi = (psi0(i+1,j) + psi0(i-1,j) - 2.0_dp*psi0(i,j))/dx**2 &
                    !         + (psi0(i,j+1) + psi0(i,j-1) - 2.0_dp*psi0(i,j))/dy**2

                    ! 4th Order FD Laplacian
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
                        ! denom = -4.0_dp - dx**2*5*psi0(i_in,j_in) **4*S1(i_in,j_in) + dx**2*7.0_dp*psi0(i_in,j_in)**(-8)*S2(i_in,j_in) 

                        ! dpsi(i_in,j_in) = (1.0_dp - omega)*dpsi(i_in,j_in) + omega*( res(i_in,j_in)*dx**2 - (dpsi(i_in+1,j_in) + dpsi(i_in-1,j_in) &
                        !                 + dpsi(i_in,j_in+1) + dpsi(i_in,j_in-1)) )/ denom


                        !----------- 4th Order FD SOR Update -----------------
                        denom = -5.0_dp - dx**2*5*psi0(i_in,j_in) **4*S1(i_in,j_in) + dx**2*7.0_dp*psi0(i_in,j_in)**(-8)*S2(i_in,j_in) 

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

                        ! 2nd Order FD Laplacian
                        ! lap_dpsi = (dpsi(i_in+1,j_in)+dpsi(i_in-1,j_in)-2.0_dp*dpsi(i_in,j_in))/dx**2 &
                        !                 + (dpsi(i_in,j_in+1)+dpsi(i_in,j_in-1)-2.0_dp*dpsi(i_in,j_in))/dy**2
                        
                        ! 4th Order FD Laplacian
                        lap_dpsi = (-dpsi(i_in-2,j_in) + 16.0_dp*dpsi(i_in-1,j_in) - 30.0_dp*dpsi(i_in,j_in) + 16.0_dp*dpsi(i_in+1,j_in) -dpsi(i_in+2,j_in))/(12.0_dp*dx**2) &
                            + (-dpsi(i_in,j_in-2) + 16.0_dp*dpsi(i_in,j_in-1) - 30.0_dp*dpsi(i_in,j_in) + 16.0_dp*dpsi(i_in,j_in+1) -dpsi(i_in,j_in+2))/(12.0_dp*dy**2)

                        Jdpsi = lap_dpsi - 5.0_dp*S1(i_in,j_in)*psi0(i_in,j_in)**4*dpsi(i_in,j_in) + 7.0_dp*S2(i_in,j_in)*psi0(i_in,j_in)**(-8)*dpsi(i_in,j_in)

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
                exit
            end if

        end do

        ! Compute frame coefficient and ahat
        e11 = psi**(-2)
        e22 = psi**(-2)
        e33 = psi**(-2)

        ahat1 = (-2.0_dp/sqrt(3.0_dp))*psi**(-3)*FD_C4_fun(dx,Nx,Ngz,1,psi)
        ahat2 = (-2.0_dp/sqrt(3.0_dp))*psi**(-3)*FD_C4_fun(dy,Nx,Ngz,2,psi)
        sigma_plus = psi**(-6)*Z_plus
        sigma_minus = psi**(-6)*Z_minus
        sigma2 = psi**(-6)*Z_2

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


        ! Save variables to patch
        patches%tl_current%soln(:,:,1) = e11 !e11
        patches%tl_current%soln(:,:,2) = 0.0_dp !e12
        patches%tl_current%soln(:,:,3) = 0.0_dp !e13
        patches%tl_current%soln(:,:,4) = 0.0_dp !e21
        patches%tl_current%soln(:,:,5) = e22 !e22
        patches%tl_current%soln(:,:,6) = 0.0_dp !e23
        patches%tl_current%soln(:,:,7) = e33 !e33
        patches%tl_current%soln(:,:,8) = sigma_plus !sigma_plus
        patches%tl_current%soln(:,:,9) = sigma_minus !sigma_minus
        patches%tl_current%soln(:,:,10) = sigma_times !sigma_times
        patches%tl_current%soln(:,:,11) = sigma2 !sigma2
        patches%tl_current%soln(:,:,12) = sigma3 !sigma3
        patches%tl_current%soln(:,:,13) = ahat1 !ahat1
        patches%tl_current%soln(:,:,14) = ahat2 !ahat2
        patches%tl_current%soln(:,:,15) = H !H
        patches%tl_current%soln(:,:,16) = nhat !nhat
        patches%tl_current%soln(:,:,17) = n_plus !n_plus
        patches%tl_current%soln(:,:,18) = n_times !n_times
        patches%tl_current%soln(:,:,19) = zeta !zeta
        patches%tl_current%soln(:,:,20) = nu1 !nu1
        patches%tl_current%soln(:,:,21) = nu2 !nu2
        patches%tl_current%soln(:,:,22) = nu3 !nu3


       call  patches%system%apply_BCs(patches%cgrid,patches%tl_current%soln)


    end subroutine



end module einstein_euler_initial_data_mod