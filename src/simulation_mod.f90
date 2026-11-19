module simulation_mod
    use real_type_mod, only: dp
    use patch_mod
    use timestepping_mod, only: rk4, rk3, initialise_rk_arrays
    use hdf5_IO_mod
    use diff_op_mod, only: FD3_C4
    use read_parameters_mod, only: t0
    implicit none

    ! public
    ! private


    type :: simulation 

    real(dp) :: CFL, t0, tend
    type(patch) :: patches
    character(len=128) :: filename
    

    contains 
    
    procedure :: evolve_system
    

    end type simulation


    contains

    subroutine evolve_system(this)
        implicit none
        class(simulation), intent(inout) :: this
        integer :: p, Nx, Ny, Ngz, Nvar 
        real(dp) :: dt, tsave, tinterval, CS_max

        !# File and Storage Buffer Variables
        integer, parameter :: buffer_size = 500
        real(dp), allocatable :: solution_buffer(:,:,:,:)
        real(dp) :: time_buffer(buffer_size)
        integer :: buffer_index
        integer :: steps
        ! Timing variables
        integer :: beginning, end
        real(dp) :: rate


        Nx = this%patches%cgrid%Nx
        Ny = this%patches%cgrid%Ny
        Ngz = this%patches%cgrid%Ngz
        Nvar = this%patches%system%Nvar

        !-----------------------------
        ! HDF Setup
        !-----------------------------

        ! Allocate buffer and save initial data
        buffer_index = 1
        allocate(solution_buffer(Nx, Ny, Nvar, buffer_size))
        
        solution_buffer(:,:,:, buffer_index) = this%patches%tl_current%soln(1:Nx,1:Ny,:)
        time_buffer(buffer_index) = this%t0

        ! Adjust how frequently we save data
        tsave = t0 ! First time to save
        tinterval = 0.05_dp ! Save every tinterval increments of coordinate time

        ! Initialise HDF5 File
        call initialise_hdf(trim(this%filename),this%patches,buffer_size)


        !-----------------------------
        ! Set initial timestep
        !-----------------------------

        ! Set timestep - This needs to be updated to account for characteristic speeds etc.
        dt = this%CFL * this%patches%cgrid%dx


        !-----------------------------
        ! Main Evolution Loop
        !-----------------------------

        !Timing code
        call system_clock(beginning, rate)

        ! Initialise Runge-Kutta arrays
        call initialise_rk_arrays(this%patches)

        do while (this%t0 < this%tend) ! Future Evolution
        ! do while (this%t0 > this%tend) ! Past Evolution

            ! Adjust timestep by size of characteristic speeds
            CS_max = 0.0_dp

            ! Access the speed stored in each patch's specific system instance
            CS_max = max(CS_max, this%patches%system%CS_x, this%patches%system%CS_y)
            

            ! print *, "CS_x = ", this%patches%system%CS_x
            ! print *, "CS_y = ", this%patches%system%CS_y

            !# Increasing t
            dt = min(this%CFL*this%patches%cgrid%dx/CS_max,&
                    this%CFL*this%patches%cgrid%dx)


            !#  Force code to finish at correct time:
            if (this%t0 + dt > this%tend) then
                dt = this%tend - this%t0
            end if

            !# Force code to save every tsave interval
            if (this%t0 + dt > tsave) then
                dt = tsave - this%t0
            end if


            !!# Decreasing t
            ! dt = -min(this%CFL*this%patches%cgrid%dx/CS_max,&
            !         this%CFL*this%patches%cgrid%dx)


            ! !#  Force code to finish at correct time:
            ! if (this%t0 + dt < this%tend) then
            !     dt = this%tend - this%t0
            ! end if

            ! !# Force code to save every tsave interval
            ! if (this%t0 + dt < tsave) then
            !     dt = tsave - this%t0
            ! end if

            steps = steps + 1


            ! Update solution using Runge Kutta routine
            call rk4(this%patches,dt)


            ! Update time after a single timestep
            ! This needs to be cleaned up! Don't need to store time in simulation and patches (why is each patch storing time twice?)
            this%t0 = this%t0 + dt
            this%patches%tl_current%t = this%patches%tl_current%t + dt
            this%patches%t = this%patches%t + dt

            ! print *, "t is", this%t0
            ! print *, "dt is", dt
            ! print *, " "
            
            !# Future Saving
            if (this%t0 >= tsave) then 
                buffer_index = buffer_index + 1
                solution_buffer(:,:,:, buffer_index) = this%patches%tl_current%soln(1:Nx,1:Ny,:)


                time_buffer(buffer_index) = this%t0
                tsave = tsave + tinterval
                print *, "t is", this%t0
                print *, "dt is", dt
                print *, " "


                
                ! Save buffer array to file when full
                if (buffer_index == buffer_size) then
                    call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx,Ny,Nvar)
                    buffer_index = 0
                end if
                
            end if

            !# Past Saving
            ! if (this%t0 <= tsave) then 
            !     buffer_index = buffer_index + 1
            !     solution_buffer(:,:,:, buffer_index) = this%patches%tl_current%soln(1:Nx,1:Ny,:)


            !     time_buffer(buffer_index) = this%t0
            !     tsave = tsave - tinterval

            !     ! print *, "t is", this%t0
            !     ! print *, "dt is", dt
            !     ! print *, " "


                
            !     ! Save buffer array to file when full
            !     if (buffer_index == buffer_size) then
            !         call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx,Ny,Nvar)
            !         buffer_index = 0
            !     end if
                
            ! end if


        end do

        ! Save any remaining data in buffer array
        if (buffer_index > 0) then
            call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx,Ny,Nvar)
        end if

        ! Close HDF file
        call close_hdf()
        deallocate(solution_buffer)


    end subroutine evolve_system



    subroutine initialise_simulation(patches,CFL,t0, tend, filename, sim_obj)
        implicit none
        type(patch), intent(in) :: patches
        type(simulation), intent(out) :: sim_obj
        real(dp) :: CFL, t0, tend
        character(len=128) :: filename
        
        sim_obj%patches = patches
        sim_obj%CFL = CFL
        sim_obj%t0 = t0
        sim_obj%tend = tend
        sim_obj%filename = filename
        

        
    end subroutine initialise_simulation
    
    
end module simulation_mod