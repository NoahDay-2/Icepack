! Standalone checks for conservative fixed-pivot welding.
program test_weld_fixed_pivot
   use icepack_kinds, only: dbl_kind
   use icepack_tracers, only: icepack_init_tracer_sizes, icepack_init_tracer_indices
   use icepack_parameters, only: icepack_init_parameters
   use icepack_fsd, only: icepack_init_fsd_bounds, fsd_weld_thermo, floe_area_c
   use icepack_warnings, only: icepack_warnings_aborted
   implicit none
   real(dbl_kind) :: a(1), init(12,1), once(12,1), repeated(12,1), hourly(12,1), d(12), n0, expected, actual
   real(dbl_kind) :: spectrum(1), wavefreq(1)
   integer :: i, method, nsub
   character(len=16) :: name
   call icepack_init_tracer_sizes(ncat_in=1, nfsd_in=12, ntrcr_in=12)
   call icepack_init_tracer_indices(nt_fsd_in=1)
   call icepack_init_fsd_bounds(write_diags=.false.)
   a = 1.0_dbl_kind
   init = 0.0_dbl_kind
   init(1,1) = 1.0_dbl_kind
   do method = 1, 2
      if (method == 1) then
         name = 'constant'
         call icepack_init_parameters(weld_method_in=trim(name), c_weld_in=1.7e-3_dbl_kind)
      else
         name = 'excluded_area'
         call icepack_init_parameters(weld_method_in=trim(name), c_weld_in=1.0e-5_dbl_kind)
      endif
      once = init; repeated = init
      call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, once, d_afsd_weld=d, weld_substeps=nsub)
      if (nsub <= 0) error stop 'fixed-pivot substep count not reported'
      do i = 1, 4
         call fsd_weld_thermo(900.0_dbl_kind, 1.0_dbl_kind, a, repeated, d_afsd_weld=d)
      enddo
      if (icepack_warnings_aborted()) error stop 'welding raised an error'
      if (abs(sum(once)-1.0_dbl_kind)>1.0e-12_dbl_kind) error stop 'ice area is not conserved'
      if (minval(once)<0.0_dbl_kind) error stop 'negative floe fraction'
      if (maxval(abs(once-repeated))>0.01_dbl_kind) error stop 'timestep dependence exceeds tolerance'
      if (once(2,1)<=0.0_dbl_kind) error stop 'smallest-bin self-collision is absent'
      if (method == 1) then
         n0=1.0_dbl_kind/floe_area_c(1)
         expected=n0/(1.0_dbl_kind+0.5_dbl_kind*1.7e-3_dbl_kind*n0*3600.0_dbl_kind)
         actual=sum(once(:,1)/floe_area_c)
         if (abs(actual/expected-1.0_dbl_kind)>0.002_dbl_kind) error stop 'constant kernel number solution mismatch'
      endif
   enddo
   ! Wave cap at the first bin must suppress pairs that would exceed it.
   call icepack_init_parameters(weld_method_in='constant', c_weld_in=1.0_dbl_kind, &
                                wave_dep_welding_in=.true.)
   init=0.0_dbl_kind; init(1,1)=1.0_dbl_kind; once=init
   spectrum=1.0_dbl_kind; wavefreq=0.1_dbl_kind
   call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, once, 0.1_dbl_kind, &
                        spectrum, wavefreq, d_afsd_weld=d)
   if (any(once/=init)) error stop 'wave cap allowed an out-of-range product'
   call icepack_init_parameters(wave_dep_welding_in=.false.)
   call icepack_init_parameters(weld_method_in='constant', c_weld_in=0.0_dbl_kind)
   once=init
   call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, once, d_afsd_weld=d)
   if (any(once/=init)) error stop 'zero welding changed state'
   ! Match the historical routine-boundary cleanup, including at zero rate.
   init=0.0_dbl_kind
   init(1,1)=0.3_dbl_kind; init(2,1)=0.7_dbl_kind-1.0e-12_dbl_kind
   init(3,1)=1.0e-12_dbl_kind
   once=init
   call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, once, d_afsd_weld=d, weld_substeps=nsub)
   if (once(3,1)/=0.0_dbl_kind .or. abs(sum(once)-1.0_dbl_kind)>1.0e-14_dbl_kind) &
      error stop 'zero-rate puny cleanup failed'
   if (nsub/=0) error stop 'zero-rate cleanup used welding substeps'
   ! Inactive freezing leaves the original tracer untouched, as before.
   once=init
   call fsd_weld_thermo(3600.0_dbl_kind, 0.0_dbl_kind, a, once, d_afsd_weld=d)
   if (any(once/=init)) error stop 'inactive welding changed the tracer'
   ! Long enough to exercise repeated subcycling but below the top boundary:
   ! compare 24 hourly calls with the analytic constant-kernel number decay.
   call icepack_init_parameters(weld_method_in='constant', c_weld_in=1.7e-3_dbl_kind)
   init=0.0_dbl_kind; init(1,1)=1.0_dbl_kind; once=init
   do i=1,24
      call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, once, d_afsd_weld=d)
   enddo
   if (icepack_warnings_aborted()) error stop '24-hour number test failed'
   if (once(12,1)>1.0e-6_dbl_kind) error stop 'analytic number test reached upper boundary'
   n0=1.0_dbl_kind/floe_area_c(1)
   expected=n0/(1.0_dbl_kind+0.5_dbl_kind*1.7e-3_dbl_kind*n0*86400.0_dbl_kind)
   actual=sum(once(:,1)/floe_area_c)
   if (abs(actual/expected-1.0_dbl_kind)>0.002_dbl_kind) error stop '24-hour number solution mismatch'
   if (abs(sum(once)-1.0_dbl_kind)>1.0e-12_dbl_kind) error stop '24-hour area is not conserved'

   ! The existing concentration and freezing gates remain effective.
   call icepack_init_parameters(weld_method_in='constant', c_weld_in=1.0_dbl_kind)
   init=0.0_dbl_kind; init(1,1)=1.0_dbl_kind
   once=init; a=0.1_dbl_kind
   call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, once, d_afsd_weld=d, weld_substeps=nsub)
   if (any(once/=init) .or. nsub/=0) error stop 'concentration gate failed'
   a=1.0_dbl_kind
   call fsd_weld_thermo(3600.0_dbl_kind, 0.0_dbl_kind, a, once, d_afsd_weld=d, weld_substeps=nsub)
   if (any(once/=init) .or. nsub/=0) error stop 'freezing gate failed'

   ! Compare the same two-hour evolution with 900, 3600 and 7200 s calls.
   call icepack_init_parameters(weld_method_in='constant', c_weld_in=10.0_dbl_kind)
   init=0.0_dbl_kind; init(5,1)=0.6_dbl_kind; init(8,1)=0.4_dbl_kind
   once=init; repeated=init; hourly=init
   call fsd_weld_thermo(7200.0_dbl_kind, 1.0_dbl_kind, a, once, d_afsd_weld=d)
   do i = 1, 8
      call fsd_weld_thermo(900.0_dbl_kind, 1.0_dbl_kind, a, repeated, d_afsd_weld=d)
   enddo
   do i = 1, 2
      call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, hourly, d_afsd_weld=d)
   enddo
   if (icepack_warnings_aborted()) error stop 'timestep comparison failed'
   if (maxval(abs(once-repeated))>0.01_dbl_kind .or. &
       maxval(abs(hourly-repeated))>0.01_dbl_kind) error stop 'two-hour timestep dependence exceeds tolerance'

   ! A top-bin overflow conserves area even though the upper boundary cannot
   ! simultaneously conserve the number of an out-of-range product.
   call icepack_init_parameters(weld_method_in='constant', c_weld_in=100.0_dbl_kind)
   init=0.0_dbl_kind
   init(11,1)=0.3_dbl_kind; init(12,1)=0.7_dbl_kind
   once=init
   call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, once, d_afsd_weld=d)
   if (icepack_warnings_aborted()) error stop 'top-bin welding raised an error'
   if (abs(sum(once)-1.0_dbl_kind)>1.0e-12_dbl_kind) error stop 'top-bin overflow lost area'
   if (once(12,1)<=init(12,1)) error stop 'top-bin overflow did not grow the top bin'
   ! A 50 m reference floe in a 50 m cover has rate K / A50 here.
   ! Pi = rate * 3600 s = 300 tests the strong-rate end of the design.
   call icepack_init_parameters(weld_method_in='constant', c_weld_in=550.0_dbl_kind)
   init=0.0_dbl_kind; init(6,1)=1.0_dbl_kind
   once=init
   call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, once, d_afsd_weld=d, weld_substeps=nsub)
   if (icepack_warnings_aborted()) error stop 'strong welding exceeded the substep limit'
   if (abs(sum(once)-1.0_dbl_kind)>1.0e-12_dbl_kind) error stop 'strong welding lost area'
   if (minval(once)<0.0_dbl_kind) error stop 'strong welding produced negative fractions'
   print *, 'fixed-pivot welding tests passed; Pi=300 substeps:', nsub
end program
