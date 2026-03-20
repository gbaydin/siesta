program ldos_to_legacy
!
! Utility to convert new LDOS format to legacy format compatible with WsXM
! 
! The new format includes:
! - Extra information in the cell record (origin, periodicity)
! - Multiple spin components (up to 4)
!
! The legacy format has:
! - Only UCELL in the first record
! - Single spin component (total charge)
!
! Usage: ./ldos_to_legacy input_file.STM.LDOS
!

implicit none

integer, parameter :: dp = selected_real_kind(15, 307)
integer, parameter :: sp = selected_real_kind(6, 37)

! Variables for file I/O
integer :: input_unit, output_unit
character(len=256) :: input_filename, output_filename
integer :: ios

! Grid parameters
real(dp) :: ucell(3,3)
real(dp) :: origin(3), dummy_logical(3)
integer :: npx, npy, npz, nspin_rho
logical :: has_extra_info

! Data arrays
real(sp), allocatable :: rho_in(:,:,:,:)  ! Input data (all spin components)
real(sp), allocatable :: rho_out(:,:,:)   ! Output data (total charge only)

! Loop indices
integer :: ix, iy, iz, ispin

! Get input filename from command line
if (command_argument_count() < 1) then
   write(*,*) 'Usage: ldos_to_legacy input_file.STM.LDOS'
   write(*,*) 'Output will be written to LDOS.legacy'
   stop
endif

call get_command_argument(1, input_filename)
output_filename = 'LDOS.legacy'

! Open input file
input_unit = 10
open(input_unit, file=trim(input_filename), form='unformatted', &
     status='old', iostat=ios)
if (ios /= 0) then
   write(*,*) 'Error opening input file: ', trim(input_filename)
   stop
endif

write(*,*) 'Reading from: ', trim(input_filename)
write(*,*) 'Writing to: ', trim(output_filename)

! Try to read the first record - it might have extra info or just UCELL
! First, try reading with extra info (new format)
has_extra_info = .true.
read(input_unit, iostat=ios) ucell, origin, dummy_logical

if (ios /= 0) then
   ! If that failed, rewind and try reading just UCELL (very old format)
   rewind(input_unit)
   has_extra_info = .false.
   read(input_unit, iostat=ios) ucell
   if (ios /= 0) then
      write(*,*) 'Error reading cell information from input file'
      close(input_unit)
      stop
   endif
endif

if (has_extra_info) then
   write(*,*) 'Input file has new format with extra cell information'
else
   write(*,*) 'Input file has intermediate format (UCELL only)'
endif

! Read grid dimensions and number of spin components
read(input_unit, iostat=ios) npx, npy, npz, nspin_rho
if (ios /= 0) then
   write(*,*) 'Error reading grid dimensions'
   close(input_unit)
   stop
endif

write(*,*) 'Grid dimensions: ', npx, ' x ', npy, ' x ', npz
write(*,*) 'Number of spin components: ', nspin_rho

! Allocate arrays
allocate(rho_in(0:npx-1, 0:npy-1, 0:npz-1, nspin_rho))
allocate(rho_out(0:npx-1, 0:npy-1, 0:npz-1))

! Read all spin components
do ispin = 1, nspin_rho
   do iz = 0, npz-1
      do iy = 0, npy-1
         read(input_unit, iostat=ios) (rho_in(ix, iy, iz, ispin), ix=0, npx-1)
         if (ios /= 0) then
            write(*,*) 'Error reading data for spin component ', ispin
            write(*,*) 'at iz=', iz, ', iy=', iy
            close(input_unit)
            stop
         endif
      enddo
   enddo
enddo

close(input_unit)
write(*,*) 'Successfully read input file'

! Compute total charge
if (nspin_rho == 1) then
   ! Non-spin-polarized case: just copy the data
   rho_out = rho_in(:,:,:,1)
   write(*,*) 'Non-spin-polarized case: copying single component'
else
   ! Spin-polarized or non-collinear case: sum first two components for total charge
   rho_out = rho_in(:,:,:,1) + rho_in(:,:,:,2)
   write(*,*) 'Spin-polarized case: summing first two components for total charge'
endif

! Write legacy format file
output_unit = 11
open(output_unit, file=trim(output_filename), form='unformatted', &
     status='replace', iostat=ios)
if (ios /= 0) then
   write(*,*) 'Error creating output file: ', trim(output_filename)
   stop
endif

! Write header in legacy format (UCELL only, no extra info)
write(output_unit) ucell

! Write grid dimensions with nspin=1 (legacy format)
write(output_unit) npx, npy, npz, 1

! Write total charge data
do iz = 0, npz-1
   do iy = 0, npy-1
      write(output_unit) (rho_out(ix, iy, iz), ix=0, npx-1)
   enddo
enddo

close(output_unit)

! Clean up
deallocate(rho_in, rho_out)

write(*,*) 'Successfully created legacy format file: ', trim(output_filename)
write(*,*) 'This file should be compatible with WsXM'

end program ldos_to_legacy
