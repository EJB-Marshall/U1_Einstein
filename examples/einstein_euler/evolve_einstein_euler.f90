program evolve_euler
use real_type_mod, only: dp
use grid_mod
use patch_mod
use read_parameters_mod
use simulation_mod
use einstein_euler_mod
use einstein_euler_initial_data_mod


implicit none
type(patch) :: patches
type(einstein_euler) :: einstein_euler_sys
type(simulation) :: einstein_euler_simulation
type(grid) :: patch_grid
integer :: beginning, end
real(dp) :: rate

!Timing code
call system_clock(beginning, rate)

!#######################################
!# Load Simulation Parameters
!#######################################
call read_params()

call create_patch_grid(0.0_dp,2.0_dp*pi,0.0_dp,2.0_dp*pi,Nx,Ny,Ngz,patch_grid)

call einstein_euler_sys%system_init(patch_grid)

call create_new_patch(patch_grid,einstein_euler_sys,t0,1,patches)

! deallocate(patch_grid)

call initialise_einstein_euler_data(patches)

!Initialise simulation
call initialise_simulation(patches,0.5_dp,t0,tend,filename,einstein_euler_simulation)

call einstein_euler_simulation%evolve_system()

call system_clock(end)
print *, "elapsed time: ", real(end - beginning) / real(rate)


end program evolve_euler




