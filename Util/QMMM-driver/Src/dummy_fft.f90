module m_fft
  ! Just to satisfy for now a dependency in read_options
  ! when used in QMMM
  
  public :: fft_set_fftw

contains

  subroutine fft_set_fftw( use_fftw_in )
    implicit none
    logical, intent(in) :: use_fftw_in

    ! do nothing here
  end subroutine fft_set_fftw

end module m_fft
