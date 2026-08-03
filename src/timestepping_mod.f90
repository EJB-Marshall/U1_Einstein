module timestepping_mod
    use real_type_mod, only: dp
    use read_parameters_mod, only: Nx, Ny, Ngz
    use patch_mod
    implicit none

    real(dp), allocatable :: y0(:,:,:), y1(:,:,:), y2(:,:,:), y3(:,:,:)
    real(dp), allocatable :: k1(:,:,:), k2(:,:,:), k3(:,:,:), k4(:,:,:)


    contains

    !-------------------------------
    ! Initialise RK Arrays
    !--------------------------------
    
    ! This routine means we allocate the temporary arrays once
    ! at the start of the evolution loop. 
    subroutine initialise_rk_arrays(patches)
        implicit none
        type(patch) :: patches

        ! Substep arrays
        allocate(y0(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar))
        allocate(y1(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar))
        allocate(y2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar))
        allocate(y3(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar))

        ! RHS arrays
        allocate(k1(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar))
        allocate(k2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar))
        allocate(k3(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar))
        allocate(k4(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar))


    end subroutine initialise_rk_arrays


    !#######################################
    !# "Classic" RK4 Solver
    !#######################################
    subroutine rk4(patches,dt)
        implicit none
        type(patch), intent(inout) :: patches
        real(dp), intent(in) :: dt
        real(dp) :: t0
        ! real(dp) :: y0(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar)
        ! real(dp) :: k1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar), &
        !             k2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar), &
        !             k3(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar), & 
        !             k4(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar)! Runge-Kutta Substeps
        ! real(dp) :: y1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar), & 
        !             y2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar), &
        !             y3(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar)
        integer :: p, k 
        real(dp) :: nu1, nu2, nu3, nu_norm, factor, eps
        integer :: i, j
        real(dp) :: eps_diss ! KO-Dissipation Parameter
        eps_diss = 0.2_dp

        ! Initialise substep arrays
        ! k1(:,:,:,:) = 0.0_dp
        ! k2(:,:,:,:) = 0.0_dp
        ! k3(:,:,:,:) = 0.0_dp
        ! k4(:,:,:,:) = 0.0_dp

        ! y0(:,:,:,:) = 0.0_dp
        ! y1(:,:,:,:) = 0.0_dp
        ! y2(:,:,:,:) = 0.0_dp
        ! y3(:,:,:,:) = 0.0_dp

        t0 = patches%tl_current%t
        y0(:,:,:) = patches%tl_current%soln

        call patches%system%apply_BCs(patches%cgrid,y0)


        ! Step 1
        call patches%system%compute_rhs(t0,y0(:,:,:),patches%cgrid,k1(:,:,:))
        y1(:,:,:) = y0(:,:,:) + 0.5_dp*dt*k1(:,:,:)

        
        call patches%system%apply_BCs(patches%cgrid,y1)

        !### Check for violations in fluid velocity constraint (Only if Evolving Primitives directly!)
        ! If necessary correct by re-scaling fluid components to max prescribed norm = 1.0 - eps
        ! eps = 1.0e-13_dp
        ! do i = 1, Nx
        !     do j = 1, Ny
        !     nu1 = y1(i,j,20)
        !     nu2 = y1(i,j,21)
        !     nu3 = y1(i,j,22)

        !     nu_norm = sqrt(nu1*nu1 + nu2*nu2 + nu3*nu3)

        !     if (nu_norm > 1.0_dp - eps) then

        !         factor = (1.0_dp - eps) / nu_norm

        !         y1(i,j,20) = nu1 * factor
        !         y1(i,j,21) = nu2 * factor
        !         y1(i,j,22) = nu3 * factor
        !     end if
        !     end do
        ! end do

        ! Apply Kreiss-Oliger Dissipation Filter
        ! do k = 1, 25
        !     ! if ((k >18) .and. (k < 23)) cycle ! Skip variables updated with LLF
        !     y1(:,:,k) = y1(:,:,k) + KO_Diss_Filter(y1(:,:,k),eps_diss)
        ! end do
        
        ! Step 2
        call patches%system%compute_rhs(t0+0.5_dp*dt,y1(:,:,:),patches%cgrid,k2(:,:,:))
        y2(:,:,:) = y0(:,:,:) + 0.5_dp*dt*k2(:,:,:)


        call patches%system%apply_BCs(patches%cgrid,y2)

        !### Check for violations in fluid velocity constraint (Only if Evolving Primitives directly!)
        ! If necessary correct by re-scaling fluid components to max prescribed norm = 1.0 - eps
        ! eps = 1.0e-13_dp
        ! do i = 1, Nx
        !     do j = 1, Ny
        !     nu1 = y2(i,j,20)
        !     nu2 = y2(i,j,21)
        !     nu3 = y2(i,j,22)

        !     nu_norm = sqrt(nu1*nu1 + nu2*nu2 + nu3*nu3)

        !     if (nu_norm > 1.0_dp - eps) then

        !         factor = (1.0_dp - eps) / nu_norm

        !         y2(i,j,20) = nu1 * factor
        !         y2(i,j,21) = nu2 * factor
        !         y2(i,j,22) = nu3 * factor
        !     end if
        !     end do
        ! end do

        ! Apply Kreiss-Oliger Dissipation Filter
        ! do k = 1, 25
        !     ! if ((k >18) .and. (k < 23)) cycle ! Skip variables updated with LLF
        !     y2(:,:,k) = y2(:,:,k) + KO_Diss_Filter(y2(:,:,k),eps_diss)
        ! end do

        ! Step 3
        call patches%system%compute_rhs(t0+0.5_dp*dt,y2(:,:,:),patches%cgrid,k3(:,:,:))
        y3(:,:,:) = y0(:,:,:) + dt*k3(:,:,:)
 
       call patches%system%apply_BCs(patches%cgrid,y3)

       !### Check for violations in fluid velocity constraint (Only if Evolving Primitives directly!)
        ! If necessary correct by re-scaling fluid components to max prescribed norm = 1.0 - eps
        ! eps = 1.0e-13_dp
        ! do i = 1, Nx
        !     do j = 1, Ny
        !     nu1 = y3(i,j,20)
        !     nu2 = y3(i,j,21)
        !     nu3 = y3(i,j,22)

        !     nu_norm = sqrt(nu1*nu1 + nu2*nu2 + nu3*nu3)

        !     if (nu_norm > 1.0_dp - eps) then

        !         factor = (1.0_dp - eps) / nu_norm

        !         y3(i,j,20) = nu1 * factor
        !         y3(i,j,21) = nu2 * factor
        !         y3(i,j,22) = nu3 * factor
        !     end if
        !     end do
        ! end do

       ! Apply Kreiss-Oliger Dissipation Filter
        ! do k = 1, 25
        !     if ((k >18) .and. (k < 23)) cycle ! Skip variables updated with LLF
        !     y3(:,:,k) = y3(:,:,k) + KO_Diss_Filter(y3(:,:,k),eps_diss)
        ! end do

        ! Step 4
        call patches%system%compute_rhs(t0+dt,y3(:,:,:),patches%cgrid,k4(:,:,:))
        y0(:,:,:) = y0(:,:,:) + dt*((1.0_dp/6.0_dp)*k1(:,:,:) + (1.0_dp/3.0_dp)*k2(:,:,:) &
                        + (1.0_dp/3.0_dp)*k3(:,:,:)  + (1.0_dp/6.0_dp)*k4(:,:,:))

        call patches%system%apply_BCs(patches%cgrid,y0)


        !### Check for violations in fluid velocity constraint (Only if Evolving Primitives directly!)
        ! If necessary correct by re-scaling fluid components to max prescribed norm = 1.0 - eps
        ! eps = 1.0e-13_dp
        ! do i = 1, Nx
        !     do j = 1, Ny
        !     nu1 = y0(i,j,20)
        !     nu2 = y0(i,j,21)
        !     nu3 = y0(i,j,22)

        !     nu_norm = sqrt(nu1*nu1 + nu2*nu2 + nu3*nu3)

        !     if (nu_norm > 1.0_dp - eps) then

        !         factor = (1.0_dp - eps) / nu_norm

        !         y0(i,j,20) = nu1 * factor
        !         y0(i,j,21) = nu2 * factor
        !         y0(i,j,22) = nu3 * factor
        !     end if
        !     end do
        ! end do
                        

        ! Apply Kreiss-Oliger Dissipation Filter
        ! do k = 1, 17
        !     ! if ((k >18) .and. (k < 23)) cycle ! Skip variables updated with LLF
        !     ! if ((k >22)) cycle ! Skip gauge variables
        !     y0(:,:,k) = y0(:,:,k) + KO_Diss_Filter(y0(:,:,k),eps_diss)
        ! end do

        
        ! Update current timelevel array
        patches%tl_current%soln = y0(:,:,:)

    end subroutine rk4


    !#######################################
    !# SSP RK3 Solver
    !#######################################
    subroutine rk3(patches,dt)
        implicit none
        type(patch), intent(inout) :: patches
        real(dp), intent(in) :: dt
        real(dp) :: t0
        ! real(dp) :: y0(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar)
        ! real(dp) :: k1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar), &
        !             k2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar), &
        !             k3(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar)
        ! real(dp) :: y1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar), & 
        !             y2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches%system%Nvar)
        integer :: p 
        real(dp) :: nu1, nu2, nu3, nu_norm, factor, eps_diss
        integer :: i, j, k
        eps_diss = 0.2_dp

        ! Initialise substep arrays
        ! k1(:,:,:) = 0.0_dp
        ! k2(:,:,:) = 0.0_dp
        ! k3(:,:,:) = 0.0_dp

        ! y1(:,:,:) = 0.0_dp
        ! y2(:,:,:) = 0.0_dp

        t0 = patches%tl_current%t
        y0(:,:,:) = patches%tl_current%soln


       call patches%system%apply_BCs(patches%cgrid,y0)

        ! Step 1
        call patches%system%compute_rhs(t0,y0(:,:,:),patches%cgrid,k1(:,:,:))
        y1(:,:,:) = y0(:,:,:) + dt*k1(:,:,:)

       call patches%system%apply_BCs(patches%cgrid,y1)

        !### Check for violations in fluid velocity constraint (Only if Evolving Primitives directly!)
        ! If necessary correct by re-scaling fluid components to max prescribed norm = 1.0 - eps
        ! eps = 1.0e-13_dp
        ! do i = 1, Nx
        !     do j = 1, Ny
        !     nu1 = y1(i,j,20)
        !     nu2 = y1(i,j,21)
        !     nu3 = y1(i,j,22)

        !     nu_norm = sqrt(nu1*nu1 + nu2*nu2 + nu3*nu3)

        !     if (nu_norm > 1.0_dp - eps) then

        !         factor = (1.0_dp - eps) / nu_norm

        !         y1(i,j,20) = nu1 * factor
        !         y1(i,j,21) = nu2 * factor
        !         y1(i,j,22) = nu3 * factor
        !     end if
        !     end do
        ! end do
        
        ! Step 2
        call patches%system%compute_rhs(t0+dt,y1(:,:,:),patches%cgrid,k2(:,:,:))
        y2(:,:,:) = y0(:,:,:) + 0.25_dp*dt*(k2(:,:,:) +k1(:,:,:))

        call patches%system%apply_BCs(patches%cgrid,y2)

        !### Check for violations in fluid velocity constraint (Only if Evolving Primitives directly!)
        ! If necessary correct by re-scaling fluid components to max prescribed norm = 1.0 - eps
        ! eps = 1.0e-13_dp
        ! do i = 1, Nx
        !     do j = 1, Ny
        !     nu1 = y2(i,j,20)
        !     nu2 = y2(i,j,21)
        !     nu3 = y2(i,j,22)

        !     nu_norm = sqrt(nu1*nu1 + nu2*nu2 + nu3*nu3)

        !     if (nu_norm > 1.0_dp - eps) then

        !         factor = (1.0_dp - eps) / nu_norm

        !         y2(i,j,20) = nu1 * factor
        !         y2(i,j,21) = nu2 * factor
        !         y2(i,j,22) = nu3 * factor
        !     end if
        !     end do
        ! end do

        ! Step 3
        call patches%system%compute_rhs(t0+0.5_dp*dt,y2(:,:,:),patches%cgrid,k3(:,:,:))
        y0(:,:,:) = y0(:,:,:) + dt*((1.0_dp/6.0_dp)*k1(:,:,:) + (1.0_dp/6.0_dp)*k2(:,:,:) &
                        + (2.0_dp/3.0_dp)*k3(:,:,:))

        call patches%system%apply_BCs(patches%cgrid,y0)


        !### Check for violations in fluid velocity constraint (Only if Evolving Primitives directly!)
        ! If necessary correct by re-scaling fluid components to max prescribed norm = 1.0 - eps
        ! eps = 1.0e-13_dp
        ! do i = 1, Nx
        !     do j = 1, Ny
        !     nu1 = y0(i,j,20)
        !     nu2 = y0(i,j,21)
        !     nu3 = y0(i,j,22)

        !     nu_norm = sqrt(nu1*nu1 + nu2*nu2 + nu3*nu3)

        !     if (nu_norm > 1.0_dp - eps) then

        !         factor = (1.0_dp - eps) / nu_norm

        !         y0(i,j,20) = nu1 * factor
        !         y0(i,j,21) = nu2 * factor
        !         y0(i,j,22) = nu3 * factor
        !     end if
        !     end do
        ! end do

        ! Apply Kreiss-Oliger Dissipation Filter
        ! do k = 1, 17
        !     ! if ((k >18) .and. (k < 23)) cycle ! Skip variables updated with LLF
        !     ! if ((k >22)) cycle ! Skip gauge variables
        !     y0(:,:,k) = y0(:,:,k) + KO_Diss_Filter(y0(:,:,k),eps_diss)
        ! end do


        
        ! Update current timelevel array
        patches%tl_current%soln = y0(:,:,:)

    end subroutine rk3




    !------------------------------------
    ! Kreiss-Oliger Dissipation Filter
    !------------------------------------

    function KO_Diss_Filter(u,eps) result(du)
        implicit none
        real(dp) :: u(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: eps
        real(dp) :: du(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)

        du = 0.0_dp

        du(1:Nx,1:Ny) = (eps/64.0_dp)*( (1.0_dp*u(-2:Nx-3,1:Ny) - 6.0_dp*u(-1:Nx-2,1:Ny) + 15.0_dp*u(0:Nx-1,1:Ny) - 20.0_dp*u(1:Nx,1:Ny) &
                        + 15.0_dp*u(2:Nx+1,1:Ny) - 6.0_dp*u(3:Nx+2,1:Ny) + 1.0_dp*u(4:Nx+3,1:Ny)) &
                        + (1.0_dp*u(1:Nx,-2:Ny-3) - 6.0_dp*u(1:Nx,-1:Ny-2) + 15.0_dp*u(1:Nx,0:Ny-1) - 20.0_dp*u(1:Nx,1:Ny) &
                        + 15.0_dp*u(1:Nx,2:Ny+1) - 6.0_dp*u(1:Nx,3:Ny+2) + 1.0_dp*u(1:Nx,4:Ny+3)) )



    end function KO_Diss_Filter


end module timestepping_mod