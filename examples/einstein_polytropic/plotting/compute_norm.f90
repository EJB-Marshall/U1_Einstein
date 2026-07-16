program read_hdf5
    use hdf5
    use real_type_mod, only: dp
    implicit none
    integer(HID_T) :: file_id, dset_id, space_id
    integer(HSIZE_T), dimension(4) :: dims_soln,  maxdims_soln
    integer(HSIZE_T), dimension(2) :: dims_coords,  maxdims_coords
    integer :: error, rank
    integer ::  k
    character(len=64) :: patch_name
    real(dp), allocatable :: ref_soln_array(:,:,:,:), ref_soln_restricted(:,:,:,:)
    real(dp), allocatable :: tmp_restricted(:,:,:,:)
    real(dp), allocatable :: soln_array(:,:,:,:), coordinates_x(:,:), coordinates_y(:,:)
    real(dp) :: dx, R, R_tmp
    real(dp), allocatable :: norm_array(:,:,:), norm_tmp(:,:)
    integer :: t_dim, N_var, N_fine, N_coarse, unit
    character(len=64) :: ref_file(1), filenames(3), file_tmp

    call h5open_f(error)

    ! This is the file name of the high-resolution reference solution
    ref_file = ["Convergence_N400_K0p4_Lmbda1"] 

    ! These are the file names of the lower resolution solutions used to compute error estimates
    filenames(1) = "Convergence_N200_K0p4_Lmbda1"
    filenames(2) = "Convergence_N100_K0p4_Lmbda1"
    filenames(3) = "Convergence_N50_K0p4_Lmbda1" 

    ! Note: error *should* return a negative value when a call is unsuccessful
    ! For further details on the HDF library/functions see: https://davis.lbl.gov/Manuals/HDF5-1.6.5/RM_H5S.html

    !#######################################################
    !# Load the reference solution
    !#######################################################

    ! Open the file
    write(file_tmp,'(A,A,A)') "../HDF_Files/", trim(ref_file(1)), ".hdf5"
    call h5fopen_f(trim(file_tmp), H5F_ACC_RDONLY_F, file_id, error)
    if (error < 0) print *, "Error opening file"

    !-------------------------------------
    ! Load the patch solution arrays
    !-------------------------------------
    ! Open the dataset
    write(patch_name, '(A,I1,A)') 'Patch_1', '/Solution_Array'
    call h5dopen_f(file_id, trim(patch_name), dset_id, error)
    if (error < 0) print *, "Error opening dataset"

    ! Get the dataspace and its size
    call h5dget_space_f(dset_id, space_id, error)
    if (error < 0) print *, "Error getting dataspace"

    ! Get rank and dimensions of dataset
    call h5sget_simple_extent_ndims_f(space_id,rank,error)
    if (error < 0) print *, "Error getting rank"

    call h5sget_simple_extent_dims_f(space_id, dims_soln, maxdims_soln,error)
    if (error < 0) print *, error, "Error getting dimensions" 

    ! Allocate data array for patches
    print *, dims_soln
    allocate(ref_soln_array(dims_soln(1),dims_soln(2),dims_soln(3),dims_soln(4)))
    t_dim = dims_soln(4)
    N_var = dims_soln(3)

    ! Read the dataset
    call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, ref_soln_array(:,:,:,:), dims_soln, error)
    if (error < 0) print *, "Error reading dataset"

    call h5dclose_f(dset_id, error)
    call h5sclose_f(space_id, error)
    

    !---------------------------------
    ! Load reference radius
    !---------------------------------

    call h5dopen_f(file_id, "Radius", dset_id, error)
    if (error < 0) print *, "Error opening dataset"

    ! Read the dataset
    call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, R, [1_8], error)
    if (error < 0) print *, "Error reading dataset"

    call h5dclose_f(dset_id, error)


    print *, "Reference solution loaded"
    print *, " "


    ! Close file
    call h5fclose_f(file_id, error)

    allocate(tmp_restricted, source = ref_soln_array )


    !#################################################################
    !# Load the lower resolution solutions and compute the norm
    !################################################################

    ! Allocate norm arrays
    allocate(norm_array(3,t_dim,2))
    allocate(norm_tmp(t_dim,2))

    do k = 1,3

        ! Open the file
        write(file_tmp,'(A,A,A)') "../HDF_Files/", trim(filenames(k)), ".hdf5"
        call h5fopen_f(trim(file_tmp), H5F_ACC_RDONLY_F, file_id, error)
        if (error < 0) print *, "Error opening file"


        !-------------------------------------
        ! Load the computational coordinates
        !-------------------------------------

        !### Xi coordinate array

        ! Open the dataset
        call h5dopen_f(file_id, "x_coordinates", dset_id, error)
        if (error < 0) print *, "Error opening dataset"

        ! Get the dataspace and its size
        call h5dget_space_f(dset_id, space_id, error)
        if (error < 0) print *, "Error getting dataspace"

        ! Get rank and dimensions of dataset
        call h5sget_simple_extent_ndims_f(space_id,rank,error)
        if (error < 0) print *, "Error getting rank"

        call h5sget_simple_extent_dims_f(space_id, dims_coords, maxdims_coords,error)
        if (error < 0) print *, error, "Error getting dimensions" 

        ! Allocate coordinate array
        allocate(coordinates_x(dims_coords(1),dims_coords(2)))

        ! Read the dataset
        call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, coordinates_x, dims_coords, error)
        if (error < 0) print *, "Error reading dataset"

        call h5dclose_f(dset_id, error)
        call h5sclose_f(space_id, error)

        dx = abs(coordinates_x(2,1)-coordinates_x(1,1))


        !### Eta coordinate array

        call h5dopen_f(file_id, "y_coordinates", dset_id, error)
        if (error < 0) print *, "Error opening dataset"

        ! Get the dataspace and its size
        call h5dget_space_f(dset_id, space_id, error)
        if (error < 0) print *, "Error getting dataspace"

        ! Get rank and dimensions of dataset
        call h5sget_simple_extent_ndims_f(space_id,rank,error)
        if (error < 0) print *, "Error getting rank"

        call h5sget_simple_extent_dims_f(space_id, dims_coords, maxdims_coords,error)
        if (error < 0) print *, error, "Error getting dimensions" 

        ! Allocate coordinate array
        allocate(coordinates_y(dims_coords(1),dims_coords(2)))

        ! Read the dataset
        call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, coordinates_y, dims_coords, error)
        if (error < 0) print *, "Error reading dataset"

        call h5dclose_f(dset_id, error)
        call h5sclose_f(space_id, error)


        !---------------------------------
        ! Check radius size matches ref
        !---------------------------------

        call h5dopen_f(file_id, "Radius", dset_id, error)
        if (error < 0) print *, "Error opening dataset"

        ! Read the dataset
        call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, R_tmp, [1_8], error)
        if (error < 0) print *, "Error reading dataset"


        if (R /= R_tmp) then
            print *, "Radius does not match reference radius!"
            print *, "Terminating program..."

            stop
        end if

        call h5dclose_f(dset_id, error)

        !-------------------------------------
        ! Load the patch solution arrays
        !-------------------------------------
        ! Open the dataset
        write(patch_name, '(A,I1,A)') 'Patch_',  '/Solution_Array'
        call h5dopen_f(file_id, trim(patch_name), dset_id, error)
        if (error < 0) print *, "Error opening dataset"

        ! Get the dataspace and its size
        call h5dget_space_f(dset_id, space_id, error)
        if (error < 0) print *, "Error getting dataspace"

        ! Get rank and dimensions of dataset
        call h5sget_simple_extent_ndims_f(space_id,rank,error)
        if (error < 0) print *, "Error getting rank"

        call h5sget_simple_extent_dims_f(space_id, dims_soln, maxdims_soln,error)
        if (error < 0) print *, error, "Error getting dimensions" 

        ! Allocate data array for patches
        print *, dims_soln
        allocate(soln_array(dims_soln(1),dims_soln(2),dims_soln(3),dims_soln(4)))

        allocate(ref_soln_restricted(dims_soln(1),dims_soln(2),dims_soln(3),dims_soln(4))) ! Restricted ref soln has same shape

        ! Read the dataset
        call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, soln_array(:,:,:,:), dims_soln, error)
        if (error < 0) print *, "Error reading dataset"

        call h5dclose_f(dset_id, error)
        call h5sclose_f(space_id, error)
        

        !------------------------------------
        ! Restrict High-Res Soln
        !------------------------------------
        N_fine = size(tmp_restricted,2)
        N_coarse = size(soln_array,2)
        call restrict_grid(N_fine,N_coarse,tmp_restricted,ref_soln_restricted)

        deallocate(tmp_restricted)
        allocate(tmp_restricted, source=ref_soln_restricted) ! Update the temporary array with the averaged values


        !-----------------------------------
        ! Compute L2 Norm
        !-----------------------------------

        call compute_l2_norm(N_coarse,dx,soln_array,ref_soln_restricted,norm_tmp)
        norm_array(k,:,:) = norm_tmp

        !-----------------------------------
        ! Deallocate arrays and close file
        !-----------------------------------

        deallocate(ref_soln_restricted)
        deallocate(soln_array)
        deallocate(coordinates_x) 
        deallocate(coordinates_y) 

        print *, "Finished iteration", k
        ! Close file
        call h5fclose_f(file_id, error)

    end do

    ! Close HDF5 library
    call h5close_f(error)

    ! Save norm array to Fortran binary file

    open(newunit=unit, file="norms.bin", status='replace', action='write', form='unformatted', access='stream')
    write(unit) norm_array
    close(unit)


contains 

!#################################################################
!# Restriction operator and L2 norm subroutines
!################################################################

subroutine compute_l2_norm(N,dx,soln_array,ref_soln_restricted,norm)
    implicit none
    integer, intent(in) :: N
    real(dp), intent(in) :: dx
    real(dp), intent(in) :: soln_array(1:N,1:N,N_var,t_dim)
    real(dp), intent(in) :: ref_soln_restricted(1:N,1:N,N_var,t_dim)
    real(dp), intent(out) :: norm(t_dim,N_var)
    integer :: i,j, nt

    norm = 0.0_dp
    do nt = 1, t_dim
        do j = 1,N
            do i = 1,N

                ! Compute sums for discrete norm
                norm(nt,:) = norm(nt,:) + dx**(2.0_dp)*(soln_array(i,j,:,nt)-ref_soln_restricted(i,j,:,nt))**(2.0_dp)

            end do
        end do
        norm(nt,:) = sqrt(norm(nt,:)) ! Take square of sum
    end do


end subroutine compute_l2_norm

subroutine restrict_grid(N_fine,N_coarse,ref_soln_array,ref_soln_restricted)
    implicit none
    integer, intent(in) :: N_fine, N_coarse
    real(dp), intent(in) :: ref_soln_array(1:N_fine,1:N_fine,N_var,t_dim)
    real(dp), intent(out) :: ref_soln_restricted(1:N_coarse,1:N_coarse,N_var,t_dim)
    integer :: i,j, nt, nv
    integer :: i_fine, j_fine

    do nt = 1, t_dim
        do nv = 1, N_var
            do j = 1, N_coarse
                    j_fine = 2*(j-1) + 1
                do i = 1, N_coarse
                    i_fine = 2*(i-1) + 1

                    ref_soln_restricted(i,j,nv,nt) = 0.25_dp*(ref_soln_array(i_fine,j_fine,nv,nt)+ref_soln_array(i_fine+1,j_fine,nv,nt)&
                                                    + ref_soln_array(i_fine,j_fine+1,nv,nt)+ref_soln_array(i_fine+1,j_fine+1,nv,nt))


                end do
            end do
        end do
    end do
    

end subroutine restrict_grid

end program read_hdf5