module mpi_topology_mod
    use real_type_mod, only: dp
    ! use read_parameters_mod, only: 


    !!################################ MPI TOPOLOGY MOD ######################################################
    !!                       
    !! This module sets up grids and patches for an MPI enabled run.
    !! 
    !! 
    !! 
    !! 
    !! 
    !! 
    !! 
    !! 
    !! 
    !! 
    !!
    !!##############################################################################################



    ! Type for MPI comm_cart on each patch
    ! Needs to have neighbour patch info, location in MPI topology, number of processes etc.
    ! 

    ! Routine for initialising comm_cart etc. for each patch

    ! Routines for creating initial grids/patches for MPI decomposition of domain -> Should this go inside the patch/grid modules? 
    ! i.e. You create MPI topologies/communicators, then use that as input for a grid/patch creation routine which only needs to know 
    ! about the total number of patches/Nx_local, Ny_local values


end module mpi_topology_mod