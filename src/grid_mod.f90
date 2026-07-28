module grid_mod
    use real_type_mod, only: dp
    use mpi 
    implicit none

    !!################################ GRID MOD ######################################################
    !!                       
    !! A grid contains the array of cell centres
    !! 
    !! 
    !! x_min - The location of the left boundary \
    !! x_max - The location of the right boundary \
    !! dx - The spatial step size \
    !! Nx - Number of cell centres in the x-direction \
    !! Ny - Number of cell centres in the y-direction
    !! Ngz - Number of ghost points at each boundary (same in x and y directions) \
    !! coordinates - The coordinates of the grid *including* ghost points, indexing (1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz) \
    !! boundary_type - True for external boundary, False for internal (MPI) boundary
    !!
    !!##############################################################################################


    type :: grid

    real(dp) :: x_min, x_max, y_min, y_max, dx, dy
    integer ::  Nx, Ny, Ngz
    real(dp), allocatable, dimension(:,:) :: coordinates_x, coordinates_y ! Computational coordinates

    ! real(dp), allocatable, dimension(:,:) :: coordinates_theta, coordinates_phi ! Physical coordinates, holdover from cubed sphere code

    logical :: boundary_type(4) ! This is only used for MPI grids, True for external boundary, False for internal (MPI) boundary
                                ! Index 1 = North Bdy, Index 2 = East Bdy, Index 3 = South Bdy, Index 4 = West Bdy


    !-----------------------------------------------------------------
    ! Grid Boundaries
    !                 North Bdy (Index = 1)
    !               [-----------------------]
    !               [                       ]
    !               [   yc                  ]
    !               [   ^                   ]
    !  West Bdy     [   |                   ] East Bdy 
    !  (Index = 4)  [   |____> xc           ] (Index = 2)
    !               [                       ]
    !               [                       ]
    !               [-----------------------]
    !                 South Bdy (Index = 3)
    !------------------------------------------------------------------

    end type grid 


    contains

    !!##############################################
    !! This subroutine sets up a single patch's 
    !! grid in *computational* coordinates
    !!
    !! For a cubed sphere, each patch should have 
    !! the same computational grid
    !!##############################################

    subroutine create_patch_grid(x_min,x_max,y_min,y_max,Nx,Ny,Ngz,patch_grid)
        implicit none
        real(dp), intent(in) :: x_min, x_max, y_min, y_max
        integer, intent(in) :: Nx, Ny, Ngz
        type(grid), intent(out) :: patch_grid
        integer ::  i

        patch_grid%x_min = x_min
        patch_grid%x_max = x_max
        patch_grid%y_min = y_min
        patch_grid%y_max = y_max
        patch_grid%Nx = Nx
        patch_grid%Ny = Ny
        patch_grid%Ngz = Ngz
        
        ! Compute spatial step size along each coordinate direction
        patch_grid%dx = (x_max-x_min)/(real(Nx,dp))
        patch_grid%dy = (y_max-y_min)/(real(Ny,dp))

        ! Create grid meshes
        allocate(patch_grid%coordinates_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz))
        allocate(patch_grid%coordinates_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz))

        do i = 1-Ngz, Nx+Ngz
            patch_grid%coordinates_x(i,:) = x_min + (real(i,dp) - 0.5_dp)*patch_grid%dx ! Compute cell centres in x direction
        end do

        do i = 1-Ngz, Ny+Ngz
            patch_grid%coordinates_y(:,i) = y_min + (real(i,dp) - 0.5_dp)*patch_grid%dy ! Compute cell centres in y direction
        end do

        ! All boundaries are external when MPI is not used
        patch_grid%boundary_type = [.True., .True., .True., .True.]

        
    end subroutine create_patch_grid

end module grid_mod