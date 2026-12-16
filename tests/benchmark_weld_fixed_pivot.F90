! Local single-category benchmark; not a coupled-model performance estimate.
program benchmark_weld_fixed_pivot
   use icepack_kinds, only: dbl_kind
   use icepack_tracers, only: icepack_init_tracer_sizes, icepack_init_tracer_indices
   use icepack_parameters, only: icepack_init_parameters
   use icepack_fsd, only: icepack_init_fsd_bounds, fsd_weld_thermo
   use icepack_warnings, only: icepack_warnings_aborted
   implicit none
   integer, parameter :: repeats=200
   integer :: case_id, strength, i, j, nsub, rate, start, finish
   real(dbl_kind) :: a(1), init(12,1), g(12,1), d(12), balance, c, elapsed, checksum
   character(len=10) :: label
   call icepack_init_tracer_sizes(ncat_in=1, nfsd_in=12, ntrcr_in=12)
   call icepack_init_tracer_indices(nt_fsd_in=1)
   call icepack_init_fsd_bounds(write_diags=.false.)
   a=0.8_dbl_kind
   do case_id=1,3
      init=0.0_dbl_kind
      if (case_id == 1) then
         label='smallest'; init(1,1)=1.0_dbl_kind
      elseif (case_id == 2) then
         label='middle'; init(6,1)=1.0_dbl_kind
      else
         label='broad'
         do i=1,12
            init(i,1)=real(i,dbl_kind)/78.0_dbl_kind
         enddo
      endif
      do strength=1,3
         if (strength == 1) balance=10.0_dbl_kind
         if (strength == 2) balance=100.0_dbl_kind
         if (strength == 3) balance=300.0_dbl_kind
         c=(balance/3600.0_dbl_kind)*6600.0_dbl_kind/a(1)
         call icepack_init_parameters(weld_method_in='constant', c_weld_in=c)
         checksum=0.0_dbl_kind
         call system_clock(start,rate)
         do j=1,repeats
            g=init
            call fsd_weld_thermo(3600.0_dbl_kind, 1.0_dbl_kind, a, g, d_afsd_weld=d, weld_substeps=nsub)
            if (icepack_warnings_aborted()) error stop 'welding failed in benchmark'
            checksum=checksum+g(12,1)
         enddo
         call system_clock(finish)
         elapsed=real(finish-start,dbl_kind)/real(rate,dbl_kind)
         write(*,'(A,1X,A,1X,A,F6.0,1X,A,I7,1X,A,F10.1,1X,A,ES12.4)') &
              'case',trim(label),'Pi=',balance,'substeps=',nsub,'microseconds/call=', &
              elapsed*1.0e6_dbl_kind/repeats,'checksum=',checksum
      enddo
   enddo
end program
