module pde_system_mod
    use real_type_mod, only: dp
    use grid_mod
    implicit none


    !!################################ PDE_SYSTEM MOD ########################################
    !!                       
    !! This provides an abstract base class for PDE systems. \
    !! When creating a specific PDE system, we will *extend* this type.
    !! 
    !! 
    !! 
    !!#########################################################################################

    type, abstract :: pde_system 

    integer :: Nvar, Nvec
    integer, allocatable :: Nvec_start(:) ! Starting index of each vector variable
    real(dp) :: CS_x, CS_y
    real(dp), allocatable :: entropy(:,:)

    contains

    ! Deferred Initialisation Procedure - This is how we will set system dependent parameters, e.g. Nvar etc.
    procedure(system_init_interface), deferred :: system_init

    ! Deferred procedures for computing RHS, boundary conditions etc.
    procedure(compute_rhs_interface), deferred :: compute_rhs

    !!! If you want non-periodic boundaries on a single patch need to implement via this subroutine
    !!! in the PDE system
    procedure(apply_BCs_interface), deferred :: apply_BCs

    end type pde_system

    ! Interfaces for PDE functions
    abstract interface 

    subroutine system_init_interface(this,cgrid)
        import pde_system, grid
        implicit none
        class(pde_system), intent(inout) ::  this
        type(grid), intent(in) :: cgrid
    
    end subroutine system_init_interface


    subroutine compute_rhs_interface(this,t,u,cgrid,dudt)
        import dp, pde_system, grid
        implicit none
        class(pde_system), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: dudt(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)

    end subroutine compute_rhs_interface


    !!! This subroutine only needs to implemented if you want non-periodic boundaries
    !!! on a single patch (i.e. reflecting/absorbing boundaries at one edge etc.)

    subroutine apply_BCs_interface(this,cgrid,u)
        import :: dp, pde_system, grid
        implicit none
        class(pde_system), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(inout) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)

    end subroutine apply_BCs_interface
    

    end interface


end module pde_system_mod