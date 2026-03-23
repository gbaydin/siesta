module fftw3_siesta_wrapper_aux
# ifdef SIESTA__FFTW
  use, intrinsic :: iso_c_binding
  include 'fftw3.f03'
#	endif
end module fftw3_siesta_wrapper_aux

module fftw3_siesta_wrapper
# ifdef SIESTA__FFTW

#ifdef __FFTW_FLOAT
  use fftw3_siesta_wrapper_aux, only: &
    fftw_plan_dft => fftwf_plan_dft, &
    fftw_plan_many_dft => fftwf_plan_many_dft, &
    fftw_plan_dft_2d => fftwf_plan_dft_2d, &
    fftw_execute_dft => fftwf_execute_dft, &
    fftw_destroy_plan => fftwf_destroy_plan, &
    FFTW_FORWARD, FFTW_BACKWARD, FFTW_ESTIMATE
#else
  use fftw3_siesta_wrapper_aux, only: &
    fftw_plan_dft, &
    fftw_plan_many_dft, &
    fftw_plan_dft_2d, &
    fftw_execute_dft, &
    fftw_destroy_plan, &
    FFTW_FORWARD, FFTW_BACKWARD, FFTW_ESTIMATE
#endif
#endif
end module fftw3_siesta_wrapper
  
