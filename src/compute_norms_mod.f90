module compute_norms_mod
    use real_type_mod, only: dp
    use read_parameters_mod, only: Nx, Ny, Ngz
    use patch_mod

    !########################################################################
    !#  Compute_norms_mod
    !#
    !# A series of routines to compute various discrete norms
    !# at a *single* timestep across all patches
    !#
    !#
    !# These are currently designed with systems which only evolve scalars
    !# and vectors - would need to be modified to include tensors
    !######################################################################

    contains

    subroutine compute_l2_norm(patches,soln_array,norm)
        implicit none
        type(patch), intent(in) :: patches(6)
        real(dp), intent(in) :: soln_array(6,1:Nx,1:Ny,patches(1)%system%Nvar)
        real(dp), allocatable, intent(out) :: norm(:)
        real(dp) :: X, Y, D, C, delta ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! 3-Metric covariant components
        real(dp) :: det_h ! 3-determinant
        real(dp) :: vector_norm
        integer :: i, j, p, k
        integer :: Nvar, Nvec
        integer, allocatable :: Nvec_start(:)

        
        Nvar = patches(1)%system%Nvar
        Nvec = patches(1)%system%Nvec
        allocate(Nvec_start(Nvec))
        Nvec_start = patches(1)%system%Nvec_start
        

        ! Allocate size of norm vector
        allocate(norm(Nvar-Nvec))

        norm = 0.0_dp
        do p = 1,6
            do j = 1,Ny
                do i = 1,Nx
                    ! All the repeated computations of coordinate and metric quantities is 
                    ! is needless - should construct all of these expressions *once* when
                    ! initialising the patch structure and never compute them again...

                    ! Compute Norms of Scalar Quantities
                    do k = 1, Nvec_start(1)-1

                        norm(k) = norm(k) + patches(p)%cgrid%dx**(2)*soln_array(p,i,j,k)**(2)

                    end do


                end do
            end do
        end do
        norm = sqrt(norm)

    end subroutine compute_l2_norm



    subroutine compute_l1_norm(patches,soln_array,norm)
        implicit none
        type(patch), intent(in) :: patches(6)
        real(dp), intent(in) :: soln_array(6,1:Nx,1:Ny,patches(1)%system%Nvar)
        real(dp), allocatable, intent(out) :: norm(:)
        real(dp) :: X, Y, D, C, delta ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! 3-Metric covariant components
        real(dp) :: det_h ! 3-determinant
        real(dp) :: vector_norm
        integer :: i, j, p, k
        integer :: Nvar, Nvec
        integer, allocatable :: Nvec_start(:)

        
        Nvar = patches(1)%system%Nvar
        Nvec = patches(1)%system%Nvec
        allocate(Nvec_start(Nvec))
        Nvec_start = patches(1)%system%Nvec_start
        

        ! Allocate size of norm vector
        allocate(norm(Nvar-Nvec))

        norm = 0.0_dp
        do p = 1,6
            do j = 1,Ny
                do i = 1,Nx

                    ! Compute Norms of Scalar Quantities
                    do k = 1, Nvec_start(1)-1

                        norm(k) = norm(k) + patches(p)%cgrid%dx**(2)*abs(soln_array(p,i,j,k))!

                    end do

                    end do
                end do
            end do

    end subroutine compute_l1_norm


    subroutine compute_integral_abs(patches,soln_array,norm)
        implicit none
        type(patch), intent(in) :: patches(6)
        real(dp), intent(in) :: soln_array(6,1:Nx,1:Ny)
        real(dp), intent(out) :: norm
        real(dp) :: X, Y, D, C, delta ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! 3-Metric covariant components
        real(dp) :: det_h ! 3-determinant
        integer :: i, j, p

                
        norm = 0.0_dp
        do p = 1,6
            do j = 1,Ny
                do i = 1,Nx


                    ! Compute Norms of Entropy
                    norm = norm + patches(p)%cgrid%dx**(2)*soln_array(p,i,j) !*sqrt(det_h) !

                end do
            end do
        end do

        norm = abs(norm)

    end subroutine compute_integral_abs

    !---------------------------------------------------------------------------------
    ! Compute norm on each patch individually, then take maximum over all patches
    !---------------------------------------------------------------------------------

    subroutine compute_l2_norm_max(patches,soln_array,norm_max)
        implicit none
        type(patch), intent(in) :: patches(6)
        real(dp), intent(in) :: soln_array(6,1:Nx,1:Ny,patches(1)%system%Nvar)
        real(dp), allocatable, intent(out) :: norm_max(:)
        real(dp), allocatable :: norm(:)
        real(dp) :: X, Y, D, C, delta ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! 3-Metric covariant components
        real(dp) :: det_h ! 3-determinant
        integer :: i, j, p, k
        integer :: Nvar, Nvec
        integer, allocatable :: Nvec_start(:)

        
        Nvar = patches(1)%system%Nvar
        Nvec = patches(1)%system%Nvec
        allocate(Nvec_start(Nvec))
        Nvec_start = patches(1)%system%Nvec_start
        

        ! Allocate size of norm vector
        allocate(norm(Nvar))
        allocate(norm_max(Nvar))

        norm_max = 0.0_dp       
        do p = 1,6
            norm = 0.0_dp
            do j = 1,Ny
                do i = 1,Nx
                    ! All the repeated computations of coordinate and metric quantities 
                    ! is needless - should construct all of these expressions *once* when
                    ! initialising the patch structure and never compute them again...

                    ! Define X,Y coordinate expressions
                    X = tan(patches(p)%cgrid%coordinates_x(i,j)) 
                    Y = tan(patches(p)%cgrid%coordinates_y(i,j)) ! Need the y coordinate at cell boundaries 
                    delta = 1.0_dp + X*X + Y*Y
                    C = sqrt(1.0_dp + X*X)
                    D = sqrt(1.0_dp + Y*Y)

                    ! Compute L2 norm of each component
                    do k = 1, Nvar

                        norm(k) = norm(k) + patches(p)%cgrid%dx**(2)*soln_array(p,i,j,k)**(2)*sqrt(det_h) !

                    end do

                    
                    end do
                end do
                norm_max = max(norm_max,sqrt(norm))
            end do

    end subroutine compute_l2_norm_max


end module compute_norms_mod