! Standalone regression test. Link against the compiled Icepack columnphysics objects.
program test_weld_soft_gate
   use icepack_kinds, only: dbl_kind
   use icepack_tracers, only: icepack_init_tracer_sizes, icepack_init_tracer_indices
   use icepack_parameters, only: icepack_init_parameters, icepack_query_parameters
   use icepack_fsd, only: icepack_init_fsd_bounds, fsd_weld_thermo
   use icepack_wavefracspec, only: icepack_wave_broken_fraction
   use icepack_warnings, only: icepack_warnings_aborted
   implicit none
   real(dbl_kind) :: initial(12,1), full(12,1), half(12,1), zero(12,1), legacy(12,1)
   real(dbl_kind) :: d(12), a(1), b, freq(3), df(3), spectrum(3)
   logical :: enabled
   call icepack_init_tracer_sizes(ncat_in=1, nfsd_in=12, ntrcr_in=12)
   call icepack_init_tracer_indices(nt_fsd_in=1)
   call icepack_init_parameters(weld_method_in='constant', c_weld_in=1.0_dbl_kind, &
                                weld_soft_gate_in=.true., wave_spec_type_in='lognormal', &
                                wave_frac_lognormal_in='ht15_split')
   call icepack_query_parameters(weld_soft_gate_out=enabled)
   if (.not. enabled) error stop 'gate parameter did not round-trip'
   call icepack_init_fsd_bounds(write_diags=.false.)
   if (icepack_warnings_aborted()) error stop 'initialisation failed'
   a = 0.8_dbl_kind
   initial = 0.0_dbl_kind
   initial(3,1) = 0.6_dbl_kind
   initial(4,1) = 0.4_dbl_kind
   full = initial; half = initial; zero = initial; legacy = initial
   call fsd_weld_thermo(1.0e-4_dbl_kind, 1.0_dbl_kind, a, full, d_afsd_weld=d, weld_gate=1.0_dbl_kind)
   call fsd_weld_thermo(1.0e-4_dbl_kind, 1.0_dbl_kind, a, half, d_afsd_weld=d, weld_gate=0.5_dbl_kind)
   call fsd_weld_thermo(1.0e-4_dbl_kind, 1.0_dbl_kind, a, zero, d_afsd_weld=d, weld_gate=0.0_dbl_kind)
   call fsd_weld_thermo(1.0e-4_dbl_kind, 1.0_dbl_kind, a, legacy, d_afsd_weld=d)
   if (maxval(abs(full - initial)) < 1.e-12_dbl_kind) error stop 'test has no welding'
   if (maxval(abs(zero - initial)) > 1.e-14_dbl_kind) error stop 'zero gate changed FSD'
   if (maxval(abs(full - legacy)) > 1.e-14_dbl_kind) error stop 'full gate changed legacy result'
   if (maxval(abs((half-initial) - 0.5_dbl_kind*(full-initial))) > 1.e-12_dbl_kind) &
      error stop 'half gate did not scale tendency'
   freq = [0.08_dbl_kind, 0.10_dbl_kind, 0.12_dbl_kind]
   df = 0.02_dbl_kind
   spectrum = 0.0_dbl_kind
   call icepack_wave_broken_fraction(freq, df, 1.0_dbl_kind, spectrum, 0.0_dbl_kind, b)
   if (b /= 0.0_dbl_kind) error stop 'no waves should produce zero broken fraction'
   call icepack_wave_broken_fraction(freq, df, 1.0_dbl_kind, spectrum, 10.0_dbl_kind, b)
   if (b /= 0.0_dbl_kind) error stop 'zero spectrum should produce zero broken fraction'
   spectrum = 100.0_dbl_kind
   call icepack_wave_broken_fraction(freq, df, 1.0_dbl_kind, spectrum, 10.0_dbl_kind, b)
   if (icepack_warnings_aborted()) error stop 'wave calculation failed'
   if (b <= 0.0_dbl_kind .or. b > 1.0_dbl_kind) error stop 'strong waves should break ice'
   call icepack_init_parameters(wave_frac_lognormal_in='tr25_split')
   call icepack_wave_broken_fraction(freq, df, 1.0_dbl_kind, spectrum, 10.0_dbl_kind, b)
   if (icepack_warnings_aborted() .or. b <= 0.0_dbl_kind .or. b > 1.0_dbl_kind) &
      error stop 'TR25 split gate calculation failed'
   print *, 'soft welding gate regression passed; strong-wave broken fraction:', b
end program
