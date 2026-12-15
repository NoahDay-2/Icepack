!  This module contains the subroutines required to fracture sea ice
!  by ocean surface waves
!
!  Theory based on:
!
!    Horvat, C., & Tziperman, E. (2015). A prognostic model of the sea-ice
!    floe size and thickness distribution. The Cryosphere, 9(6), 2119–2134.
!    doi:10.5194/tc-9-2119-2015
!
!  and implementation described in:
!
!    Roach, L. A., Horvat, C., Dean, S. M., & Bitz, C. M. (2018). An emergent
!    sea ice floe size distribution in a global coupled ocean--sea ice model.
!    Journal of Geophysical Research: Oceans, 123(6), 4322–4337.
!    doi:10.1029/2017JC013692
!
!  now with some modifications to allow direct input of ocean surface wave spectrum.
!
!  We calculate the fractures that would occur if waves enter a fully ice-covered
!  region defined in one dimension in the direction of propagation, and then apply
!  the outcome proportionally to the ice-covered fraction in each grid cell. Assuming
!  that sea ice flexes with the sea surface height field, strains are computed on this
!  sub-grid-scale 1D domain. If the strain between successive extrema exceeds a critical
!  value new floes are formed with diameters equal to the distance between the extrema.
!
!  authors: 2016-8 Lettie Roach, NIWA/VUW
!
!
      module icepack_wavefracspec

      use icepack_kinds
      use icepack_parameters, only: p01, p5, c0, c1, c2, c3, c4, c10
      use icepack_parameters, only: bignum, puny, gravit, pi, rhow, rhoi
      use icepack_parameters, only: wave_spec_type, wave_height_type, &
         lognormal_reference => wave_frac_lognormal ! namelist wave_frac_lognormal
      use icepack_parameters, only: wavefrac_min_sig_ht, straincrit, critical_strain, &
         critical_probability, wave_frac_timescale
      use icepack_tracers, only: nt_fsd, ncat, nfsd
      use icepack_warnings, only: warnstr, icepack_warnings_add
      use icepack_warnings, only: icepack_warnings_setabort,  icepack_warnings_aborted
      use icepack_fsd

      implicit none
      private
      public :: icepack_init_wave, icepack_step_wavefracture, icepack_wave_broken_fraction

      real (kind=dbl_kind), parameter  :: &
         swh_minval = 0.01_dbl_kind,  & ! minimum value of wave height (m)
         D          = 1.e4_dbl_kind,  & ! domain size
         dx         = c1,             & ! domain spacing
         threshold  = c10               ! peak-finding threshold -
                                        ! points are defined to be extrema if they
                                        ! are a local max or min over a distance
                                        ! of 10m on both sides, based on the
                                        ! observations of Toyota et al. (2011) who
                                        ! find this to be the order of the smallest
                                        ! floe size affected by wave fracture

      integer (kind=int_kind), parameter :: &
         nx = 10000         ! number of points in domain

      integer (kind=int_kind), parameter :: &
         max_no_iter = 100 ! max no of iterations to compute wave fracture


!=======================================================================

      contains

!=======================================================================
!autodocument_start icepack_init_wave
!  Initialize the wave spectrum and frequencies for the FSD
!
!  authors: 2018 Lettie Roach, NIWA/VUW

      subroutine icepack_init_wave(nfreq,                 &
                                   wave_spectrum_profile, &
                                   wavefreq, dwavefreq)

      integer(kind=int_kind), intent(in) :: &
         nfreq                    ! number of wave frequencies

      real(kind=dbl_kind), dimension(:), intent(out) :: &
         wave_spectrum_profile, & ! ocean surface wave spectrum as a function of frequency
                                  ! power spectral density of surface elevation, E(f) (units m^2 s)
         wavefreq,              & ! wave frequencies (s^-1)
         dwavefreq                ! wave frequency bin widths (s^-1)

!autodocument_end
      ! local variables
      integer (kind=int_kind) :: k

      real(kind=dbl_kind), dimension(100) :: &
         wave_spectrum_data       ! default values for nfreq profile

      ! set for 25 frequencies

      wave_spectrum_data = c0

      ! FOR TESTING ONLY - do not use for actual runs!!
      wave_spectrum_data(1) = 0.00015429197810590267
      wave_spectrum_data(2) = 0.002913531381636858
      wave_spectrum_data(3) = 0.02312942035496235
      wave_spectrum_data(4) = 0.07201970368623734
      wave_spectrum_data(5) = 0.06766948103904724
      wave_spectrum_data(6) = 0.005527883302420378
      wave_spectrum_data(7) = 3.326293881400488e-05
      wave_spectrum_data(8) = 6.815936703929992e-10
      wave_spectrum_data(9) = 2.419401186610744e-20

      do k = 1, nfreq
         wave_spectrum_profile(k) = wave_spectrum_data(k)
      enddo

      ! hardwired for wave coupling with NIWA version of Wavewatch
      ! From Wavewatch, f(n+1) = C*f(n) where C is a constant set by the user
      ! These freq are for C = 1.1
      wavefreq = (/0.04118,     0.045298,    0.0498278,   0.05481058,  0.06029164, &
                   0.06632081,  0.07295289,  0.08024818,  0.08827299,  0.09710029, &
                   0.10681032,  0.11749136,  0.1292405,   0.14216454,  0.15638101, &
                   0.17201911,  0.18922101,  0.20814312,  0.22895744,  0.25185317, &
                   0.27703848,  0.30474234,  0.33521661,  0.36873826,  0.40561208/)

      ! boundaries of bin n are at f(n)*sqrt(1/C) and f(n)*sqrt(C)
      dwavefreq(:) = wavefreq(:)*(SQRT(1.1_dbl_kind) - SQRT(c1/1.1_dbl_kind))

      end subroutine icepack_init_wave

!=======================================================================
!
!  Calculate the change in the FSD arising from wave fracture
!
!  authors: 2017 Lettie Roach, NIWA/VUW
!
      function get_dafsd_wave(afsd_init, fracture_hist, frac, breakable) &
                              result(d_afsd)

      real (kind=dbl_kind), dimension (:), intent(in) :: &
         afsd_init, fracture_hist

      real (kind=dbl_kind), dimension (:,:), intent(in) :: &
         frac

      logical (kind=log_kind), dimension (:), intent(in), optional :: &
         breakable     ! parent floe size categories allowed to fracture

      ! output
      real (kind=dbl_kind), dimension (nfsd) :: &
         d_afsd

      ! local variables
      real (kind=dbl_kind), dimension (nfsd) :: &
         loss, gain, omega

      integer (kind=int_kind) :: k

      character(len=*),parameter :: subname='(get_dafsd_wave)'

      do k = 1, nfsd
         ! fracture_hist is already normalized
         omega(k) = afsd_init(k)*SUM(fracture_hist(1:k-1))
      end do
      if (present(breakable)) then
         where (.not. breakable) omega = c0
      endif

      loss = omega

      do k =1,nfsd
         gain(k) = SUM(omega*frac(:,k))
      end do

      d_afsd(:) = gain(:) - loss(:)

      if (SUM(d_afsd(:)) > puny) then
         write(warnstr,*) subname, 'area not conserved, waves'
         call icepack_warnings_add(warnstr)
      endif

      WHERE (ABS(d_afsd).lt.puny) d_afsd = c0

      end  function get_dafsd_wave

!=======================================================================
!autodocument_start icepack_step_wavefracture
!
!  Given fracture histogram computed from local wave spectrum, evolve
!  the floe size distribution
!
!  authors: 2018 Lettie Roach, NIWA/VUW
!
      subroutine icepack_step_wavefracture(                  &
                  dt,            nfreq,                      &
                  aice,          vice,            aicen,     &
                  wave_spectrum, wavefreq,        dwavefreq, &
                  trcrn,         d_afsd_wave,     wave_height)

      integer (kind=int_kind), intent(in) :: &
         nfreq           ! number of wave frequency categories

      real (kind=dbl_kind), intent(in) :: &
         dt,           & ! time step
         aice,         & ! ice area fraction
         vice            ! ice volume per unit area

      real (kind=dbl_kind), dimension(ncat), intent(in) :: &
         aicen           ! ice area fraction (categories)

      real (kind=dbl_kind), dimension (:), intent(in) :: &
         wavefreq,     & ! wave frequencies (s^-1)
         dwavefreq       ! wave frequency bin widths (s^-1)

      real (kind=dbl_kind), dimension(:), intent(in) :: &
         wave_spectrum   ! ocean surface wave spectrum as a function of frequency
                         ! power spectral density of surface elevation, E(f) (units m^2 s)

      real (kind=dbl_kind), dimension(:,:), intent(inout) :: &
         trcrn           ! tracer array

      real (kind=dbl_kind), dimension(:), intent(out) :: &
         d_afsd_wave     ! change in fsd due to waves

      real (kind=dbl_kind), intent(in), optional :: &
         wave_height     ! significant wave height (m)

      real (kind=dbl_kind), dimension(nfsd,ncat) :: &
         d_afsdn_wave    ! change in fsd due to waves, per category

!autodocument_end
      ! local variables
      integer (kind=int_kind) :: &
         n, k,  &
         nsubt, & ! number of subcycles
         max_nsubt ! number of subcycles before warning

      real (kind=dbl_kind), dimension (nfsd, nfsd) :: &
         frac

      real (kind=dbl_kind) :: &
         hbar         , & ! mean ice thickness
         elapsed_t    , & ! elapsed subcycling time
         subdt        , & ! subcycling time step
         cons_error       ! area conservation error

      real (kind=dbl_kind), dimension (nfsd) :: &
         fracture_hist, & ! fracture histogram
         afsd_init    , & ! tracer array
         afsd_tmp     , & ! tracer array
         d_afsd_tmp       ! change

      real (kind=dbl_kind) :: &
           local_sig_ht, &
           diameter_limit, & ! lognormal breakup: parents at or below this diameter do not break (m)
           broken_fraction   ! lognormal breakup: broken fraction b(r) (1 unless ht15_split or tr25_split)

      logical (kind=log_kind), dimension (nfsd) :: &
         breakable        ! parent floe size categories allowed to fracture

      real (kind=dbl_kind), parameter :: &
         max_subexposure = 0.1_dbl_kind ! lognormal breakup: largest sub-step, in units of breakup exposure

      character(len=*),parameter :: &
         subname='(icepack_step_wavefracture)'
      
         

      !------------------------------------
      !------------------------------------

      ! initialize
      d_afsd_wave    (:)   = c0
      d_afsdn_wave   (:,:) = c0
      fracture_hist  (:)   = c0

      ! if all ice is not in first floe size category
      if (.NOT. ALL(trcrn(nt_fsd,:).ge.c1-puny)) then

         ! set significant wave height
         if (present(wave_height)) then
            local_sig_ht = wave_height
         elseif (trim(wave_height_type) == 'coupled') then
            call icepack_warnings_add(subname//&
            ' ERROR: wave_height_type=coupled but no wave height data found')
            call icepack_warnings_setabort(.true.,__FILE__,__LINE__)
            return
         else
            ! Derive significant wave height from the displacement variance.
            local_sig_ht = c4 * sqrt(max(c0, sum(wave_spectrum * dwavefreq)))
         endif

      ! do not try to fracture for minimal ice concentration or zero wave spectrum
      ! if ((aice > p01).and.(MAXVAL(wave_spectrum(:)) > puny)) then
      if ((aice > p01).and.(local_sig_ht > wavefrac_min_sig_ht)) then
      ! if ((aice > p01).and.(local_sig_ht>0.1_dbl_kind)) then

         hbar = vice / aice

         ! calculate fracture histogram
         breakable(:) = .true.
         max_nsubt = 100
         if (trim(wave_spec_type) .eq. 'lognormal') then
            if (wave_frac_timescale <= c0) then
               call icepack_warnings_add(subname//' ERROR: wave_frac_timescale must be positive')
               call icepack_warnings_setabort(.true.,__FILE__,__LINE__)
               return
            endif
            call wave_frac_lognormal(nfreq, wave_spec_type, &
                           wavefreq, dwavefreq, &
                           hbar, wave_spectrum, fracture_hist, diameter_limit, broken_fraction)
            ! parents no larger than the daughter limit do not break further
            breakable(:) = c2*floe_rad_c(:) > diameter_limit
            ! sub-steps are capped, so allow for their expected number
            max_nsubt = 100 + ceiling(dt / (max_subexposure*wave_frac_timescale))
         else
            call wave_frac(nfreq, &
                           wavefreq, dwavefreq, &
                           hbar, wave_spectrum, fracture_hist)
         endif

         if (icepack_warnings_aborted(subname)) return

         ! if fracture occurs
         if (MAXVAL(fracture_hist) > puny) then
            ! protect against small numerical errors
            call icepack_cleanup_fsd (trcrn(nt_fsd:nt_fsd+nfsd-1,:) )
            if (icepack_warnings_aborted(subname)) return

            do n = 1, ncat

              afsd_init(:) = trcrn(nt_fsd:nt_fsd+nfsd-1,n)

              ! if there is ice, and a FSD, and not all ice is the smallest floe size
              if ((aicen(n) > puny) .and. (SUM(afsd_init(:)) > puny) &
                                    .and.     (afsd_init(1) < c1)) then

                 afsd_tmp =  afsd_init

                  ! frac does not vary within subcycle
                  frac(:,:) = c0
                  do k = 2, nfsd
                     frac(k,1:k-1) = fracture_hist(1:k-1)
                  end do
                  do k = 1, nfsd
                     if (SUM(frac(k,:)) > c0) frac(k,:) = frac(k,:)/SUM(frac(k,:))
                  end do

                  ! adaptive sub-timestep
                  elapsed_t = c0
                  cons_error = c0
                  nsubt = 0
                  DO WHILE (elapsed_t < dt)
                     nsubt = nsubt + 1

                     ! if all floes in smallest category already, exit
                     if (afsd_tmp(1).ge.c1-puny) EXIT

                     ! calculate d_afsd using current afstd
                     d_afsd_tmp = get_dafsd_wave(afsd_tmp, fracture_hist, frac, breakable)
                     ! lognormal rates are per unit of breakup exposure (wave_frac_timescale seconds)
                     if (trim(wave_spec_type) .eq. 'lognormal') &
                        d_afsd_tmp = d_afsd_tmp * broken_fraction / wave_frac_timescale
                     ! nothing left that can break, for example below the lognormal breakup limit
                     if (ALL(d_afsd_tmp == c0)) EXIT

                     ! check in case wave fracture struggles to converge
                     if (nsubt>max_nsubt) then
                        write(warnstr,*) subname, &
                          'warning: step_wavefracture struggling to converge'
                        call icepack_warnings_add(warnstr)
                     endif

                     ! required timestep
                     subdt = get_subdt_fsd(afsd_tmp, d_afsd_tmp)
                     subdt = MIN(subdt, dt)
                     ! cap lognormal sub-steps for accuracy and end exactly at dt
                     if (trim(wave_spec_type) .eq. 'lognormal') &
                        subdt = MIN(subdt, max_subexposure*wave_frac_timescale, dt - elapsed_t)
                     ! guard against a zero sub-step. A category holding all the ice
                     ! still breaks: its own sub-step limit is afsd/|d_afsd| > 0.
                     if (trim(wave_spec_type) .eq. 'lognormal') then
                        if (subdt <= c0) EXIT
                     endif

                     ! update afsd
                     afsd_tmp = afsd_tmp + subdt * d_afsd_tmp(:)

                     ! check conservation and negatives
                     if (MINVAL(afsd_tmp) < -puny) then
                        write(warnstr,*) subname, 'wb, <0 loop'
                        call icepack_warnings_add(warnstr)
                     endif
                     if (MAXVAL(afsd_tmp) > c1+puny) then
                        write(warnstr,*) subname, 'wb, >1 loop'
                        call icepack_warnings_add(warnstr)
                     endif

                     ! update time
                     elapsed_t = elapsed_t + subdt

                  END DO ! elapsed_t < dt

                  ! In some cases---particularly for strong fracturing---the equation
                  ! for wave fracture does not quite conserve area.
                  ! With the dummy wave forcing, this happens < 2% of the time (in
                  ! 1997) and is always less than 10^-7.
                  ! Simply renormalizing may cause the first floe size
                  ! category to reduce, which is not physically allowed
                  ! to happen. So we adjust here
                  cons_error = SUM(afsd_tmp) - c1

                  ! area loss: add to first category
                  if (cons_error.lt.c0) then
                      afsd_tmp(1) = afsd_tmp(1) - cons_error
                  else
                  ! area gain: take it from the largest possible category
                  do k = nfsd, 1, -1
                     if (afsd_tmp(k).gt.cons_error) then
                        afsd_tmp(k) = afsd_tmp(k) - cons_error
                        EXIT
                     end if
                  end do
                  end if

                  ! update trcrn
                  trcrn(nt_fsd:nt_fsd+nfsd-1,n) = afsd_tmp/SUM(afsd_tmp)
                  call icepack_cleanup_fsd (trcrn(nt_fsd:nt_fsd+nfsd-1,:) )
                  if (icepack_warnings_aborted(subname)) return

                  ! for diagnostics
                  d_afsdn_wave(:,n) = afsd_tmp(:) - afsd_init(:)
                  d_afsd_wave (:)   = d_afsd_wave(:) + aicen(n)*d_afsdn_wave(:,n)
               endif ! aicen > puny
            enddo    ! n
        endif ! fracture hist > 0

      endif          ! aice > p01
      endif         ! all small floes

      end subroutine icepack_step_wavefracture

!=======================================================================
!
!  Calculates functions to describe the change in the FSD when waves
!  fracture ice, given a wave spectrum (1D frequency, nfreq (default 25)
!  frequency bins)
!
!  We calculate extrema and if these are successive maximum,
!  minimum, maximum or vice versa, and have strain greater than a
!  critical strain, break ice and create new floes with lengths equal
!  to these distances. Based on MatLab code written by Chris Horvat,
!  from Horvat & Tziperman (2015).
!
!  Note that a realization of sea surface height requires a random phase.
!
!  authors: 2018 Lettie Roach, NIWA/VUW

      subroutine wave_frac(nfreq, &
                           wavefreq, dwavefreq, &
                           hbar, spec_efreq, frac_local)

      integer (kind=int_kind), intent(in) :: &
         nfreq         ! number of wave frequency categories

      real (kind=dbl_kind),  intent(in) :: &
         hbar          ! mean ice thickness (m)

      real (kind=dbl_kind), dimension (:), intent(in) :: &
         wavefreq,   & ! wave frequencies (s^-1)
         dwavefreq,  & ! wave frequency bin widths (s^-1)
         spec_efreq    ! wave spectrum (m^2 s)

      real (kind=dbl_kind), dimension (nfsd), intent(out) :: &
         frac_local    ! fracturing histogram

      ! local variables

      integer (kind=int_kind) :: j, k, iter, loop_max_iter

      real (kind=dbl_kind) :: &
         fracerror ! difference between successive histograms

      real (kind=dbl_kind), parameter :: &
         errortol = 6.5e-4  ! tolerance in error between successive histograms

      real (kind=dbl_kind), dimension(nfreq) :: &
         lambda,                   & ! wavelengths (m)
         spec_coeff,               &
         phi, rand_array, summand

      real (kind=dbl_kind), dimension(nx) :: &
         fraclengths

      real (kind=dbl_kind), dimension(nx) :: &
         X,  &    ! spatial domain (m)
         eta      ! sea surface height field (m)

      real (kind=dbl_kind), dimension(nfsd) :: &
         frachistogram, & ! histogram
         prev_frac_local  ! previous histogram

      character(len=*),parameter :: &
         subname='(wave_frac)'


      if (trim(wave_spec_type).eq.'random') then
          ! run wave fracture to convergence
          loop_max_iter = max_no_iter
      else
          loop_max_iter = 1
      end if

      ! spatial domain
      do j = 1, nx
         X(j)= j*dx
      end do

      ! dispersion relation
      lambda (:) = gravit/(c2*pi*wavefreq (:)**2)

      ! spectral coefficients
      spec_coeff = sqrt(c2*spec_efreq*dwavefreq)

      ! initialize frac lengths
      fraclengths(:) = c0
      prev_frac_local(:) = c0
      frachistogram(:) = c0
      fracerror = bignum

      ! loop while fracerror greater than error tolerance
      iter = 0
      do while (iter < loop_max_iter .and. fracerror > errortol)
         iter = iter + 1

         ! Phase for each Fourier component may be constant or
         ! a random phase that varies in each i loop
         ! See documentation for discussion
         if (trim(wave_spec_type).eq.'random') then
            call RANDOM_NUMBER(rand_array)
            if (icepack_warnings_aborted(subname)) return
         else
            rand_array(:) = p5
         endif
         phi = c2*pi*rand_array

         do j = 1, nx
            ! SSH field in space (sum over wavelengths, no attenuation)
            summand = spec_coeff*COS(2*pi*X(j)/lambda+phi)
            eta(j)  = SUM(summand)
         end do

         fraclengths(:) = c0
         if ((SUM(ABS(eta)) > puny).and.(hbar > puny)) then
            call get_fraclengths(X, eta, fraclengths, hbar)
            if (icepack_warnings_aborted(subname)) return
         end if

         ! convert from diameter to radii
         fraclengths(:) = fraclengths(:)/c2

         if (ALL(fraclengths.lt.floe_rad_l(1))) then
            frac_local(:) = c0
         else
            ! bin into FS cats
            ! accumulate the frac histogram each iteration
            do j = 1, size(fraclengths)
               if (fraclengths(j).gt.floe_rad_l(1)) then
                  do k = 1, nfsd-1
                     if ((fraclengths(j) >= floe_rad_l(k)) .and. &
                         (fraclengths(j) < floe_rad_l(k+1))) then
                        frachistogram(k) = frachistogram(k) + 1
                     end if
                  end do
               if (fraclengths(j)>floe_rad_l(nfsd)) frachistogram(nfsd) = frachistogram(nfsd) + 1
               end if
            end do

            do k = 1, nfsd
               frac_local(k) = floe_rad_c(k)*frachistogram(k)
            end do

            ! normalize
            if (SUM(frac_local) /= c0) frac_local(:) = frac_local(:) / SUM(frac_local(:))

         end if

         ! wave fracture run to convergence
         if (trim(wave_spec_type).eq.'random') then

             ! check avg frac local against previous iteration
             fracerror = SUM(ABS(frac_local - prev_frac_local))/nfsd

             ! save histogram for next iteration
             prev_frac_local = frac_local

         end if

      END DO

      if (iter >= max_no_iter) then
         write(warnstr,*) subname,'warning: wave_frac struggling to converge'
         call icepack_warnings_add(warnstr)
      endif

      end subroutine wave_frac

!===========================================================================
!
!  Given the (attenuated) sea surface height, find the strain across triplets
!  of max, min, max or min, max, min (local extrema within 10m).
!  If this strain is greater than the  critical strain, ice can fracture
!  and new floes are formed with sizes equal to the distances between
!  extrema. Based on MatLab code written by Chris Horvat,
!  from Horvat & Tziperman (2015).
!
!  authors: 2016 Lettie Roach, NIWA/VUW
!
      subroutine get_fraclengths(X, eta, fraclengths, hbar)

      real (kind=dbl_kind), intent(in) :: &
         hbar             ! mean thickness (m)

      real (kind=dbl_kind), intent(in), dimension (nx) :: &
         X, &              ! spatial domain (m)
         eta               ! sea surface height field (m)

      real (kind=dbl_kind), intent(inout), dimension (nx) :: &
         fraclengths      ! The distances between fracture points
                          ! Size cannot be greater than nx.
                          ! In practice, will be much less

      ! local variables
      integer (kind=int_kind) :: &
         spcing,        & ! distance over which to search for extrema on each side of point
         j, k,          & ! indices to iterate over domain
         first, last,   & ! indices over which to search for extrema
         j_neg,         & ! nearest extrema backwards
         j_pos,         & ! nearest extrema forwards
         n_above          ! number of points where strain is above critical

      real (kind=dbl_kind), dimension(nx) :: &
         fracdistances, & ! distances in space where fracture has occurred
         strain           ! the strain between triplets of extrema

      logical (kind=log_kind), dimension(nx) :: &
         is_max, is_min,& ! arrays to hold whether each point is a local max or min
         is_extremum,   & ! or extremum
         is_triplet       ! or triplet of extrema

      real (kind=dbl_kind) :: &
         denominator,   & ! denominator in strain equation
         delta,         & ! difference in x between current and prev extrema
         delta_pos        ! difference in x between next and current extrema

      integer (kind=int_kind), dimension(1) :: &
         maxj, minj       ! indices of local max and min

      ! ------- equivalent of peakfinder2
      ! given eta and spcing, compute extremelocs in ascending order
      spcing = nint(threshold/dx)

      is_max = .false.
      is_min = .false.
      is_extremum = .false.
      is_triplet = .false.
      strain = c0
      j_neg = 0
      j_pos = 0
      fraclengths(:) = c0

      ! search for local max and min within spacing
      ! on either side of each point

      do j = 1, nx

         ! indices within which to search for local max and min
         first = MAX(1,j-spcing)
         last  = MIN(nx,j+spcing)

         ! location of max and min within spacing
         maxj = MAXLOC(eta(first:last))
         minj = MINLOC(eta(first:last))

         ! current j is the max or the min, save it
         if (maxj(1)+first-1 == j) is_max(j) = .true.
         if (minj(1)+first-1 == j) is_min(j) = .true.

         ! save whether max or min in one array
         if (is_min(j).or.is_max(j)) is_extremum(j) = .true.
      end do

      ! loop over points
      ! nothing can happen at the first or last
      do j = 2, nx-1
         if (is_extremum(j)) then
            if (j == 2) then
               if (is_extremum(1)) j_neg = 1
            else
               do k = j-1, 1, -1
                  if (is_extremum(k)) then
                     j_neg = k
                     EXIT
                  end if
               end do
            end if

            do k = j+1, nx
               if (is_extremum(k)) then
                  j_pos = k
                  EXIT
               end if
            end do

            ! find triplets of max and min
            if ((j_neg > 0).and.(j_pos > 0)) then
               if (is_max(j_neg).and.is_min(j).and.is_max(j_pos)) &
                  is_triplet(j) = .true.
               if (is_min(j_neg).and.is_max(j).and.is_min(j_pos)) &
                  is_triplet(j) = .true.
            end if

            ! calculate strain
            if (is_triplet(j)) then

               ! finite differences
               delta_pos = X(j_pos) - X(j    )
               delta     = X(j    ) - X(j_neg)

               ! This equation differs from HT2015 by a factor 2 in numerator
               ! and eta(j_pos). This is the correct form of the equation.

               denominator = delta*delta_pos*(delta+delta_pos)

               if (denominator.ne.c0) &
                   strain(j) = ABS(hbar*(eta(j_neg)* delta_pos &
                                - eta(j    )*(delta_pos+delta) &
                                + eta(j_pos)*           delta) &
                                / denominator)

            end if ! is triplet
         end if ! is extremum

      end do ! loop over j

      n_above = COUNT(strain > straincrit)
      fracdistances(:) = c0

      ! only do if we have some strains exceeding strain crit
      if (n_above>0) then

          k = 0
          do j = 1, nx
            if (strain(j) > straincrit) then
              k = k + 1
              fracdistances(k) = X(j)
            end if
          end do

          do j = 1, n_above-1
              fraclengths(j) = fracdistances(j+1) - fracdistances(j)
          end do


      end if ! n_above

      end subroutine get_fraclengths

!=======================================================================
!
!  Calculates functions to describe the change in the FSD when waves
!  fracture ice, given a wave spectrum.
!
!  1. Calculate the strain criterion of Williams et al. (2013ab)
!  2. If strain > critical strain then commence breakup
!  3. Rather than computing fracture lengths like Horvat and Tziperman (2015), 
!     we use a log-normal distribution for the fracture histgram
!  
! Note: The lognormal parametersation was fit from offline simulations of
!       the Horvat and Tziperman (2015) breakup model but with the 
!       ice-covered dispersion relation (rather than the open water).
!       The mean and coefficient of variation of daughter diameter depend
!       on the strain-weighted wavelength and on the ratio of significant
!       strain to its critical value. Daughters below the second floe size
!       category are discarded and the upper tail goes into the last one.
!
!  References:
!
!    Horvat, C. and Tziperman, E. (2015)
!    A prognostic model of the sea-ice floe size and thickness distribution, 
!    The Cryosphere, 9, 2119–2134, https://doi.org/10.5194/tc-9-2119-2015
!
!    Williams, T., Bennetts, L., Squire, S., Dumont, D., Bertino, L., (2013a)
!    Wave–ice interactions in the marginal ice zone. Part 1: Theoretical foundations,
!    Ocean Modelling, 71, pp. 81–91, https://doi.org/10.1016/j.ocemod.2013.05.010

!    Williams, T., Bennetts, L., Squire, S., Dumont, D., Bertino, L., (2013b)
!    Wave–ice interactions in the marginal ice zone. Part 2: Numerical implementation 
!    and sensitivity studies along 1D transects of the ocean surface,
!    Ocean Modelling, 71, pp. 92–101, https://doi.org/10.1016/j.ocemod.2013.05.011
!
!  authors: 2026 Noah Day, UniMelb

      subroutine icepack_wave_broken_fraction(wavefreq, dwavefreq, hbar, &
                                              spectrum, wave_height, broken)
      ! Use the fracture calculation and its wave-height/strain thresholds.
      real(kind=dbl_kind), intent(in) :: wavefreq(:), dwavefreq(:), hbar, spectrum(:), wave_height
      real(kind=dbl_kind), intent(out) :: broken
      real(kind=dbl_kind) :: hist(nfsd), candidate

      broken = c0
      if (wave_height <= wavefrac_min_sig_ht) return
      call wave_frac_lognormal(size(wavefreq), wave_spec_type, wavefreq, dwavefreq, &
                               hbar, spectrum, hist, broken_fraction=candidate)
      if (icepack_warnings_aborted()) return
      if (maxval(hist) > puny) broken = max(c0, min(c1, candidate))
      end subroutine icepack_wave_broken_fraction

!=======================================================================

      subroutine wave_frac_lognormal(nfreq, wave_spec_type, &
                           wavefreq, dwavefreq, &
                           hbar, spec_efreq, frac_local, diameter_limit, &
                           broken_fraction)

      integer (kind=int_kind), intent(in) :: &
         nfreq         ! number of wave frequency categories

      character (len=char_len), intent(in) :: &
        wave_spec_type ! type of wave spectrum forcing

      real (kind=dbl_kind),  intent(in) :: &
         hbar          ! mean ice thickness (m)

      real (kind=dbl_kind), dimension (:), intent(in) :: &
         wavefreq,   & ! wave frequencies (s^-1)
         dwavefreq,  & ! wave frequency bin widths (s^-1)
         spec_efreq    ! wave spectrum (m^2 s)

      real (kind=dbl_kind), dimension (nfsd), intent(out) :: &
         frac_local    ! fracturing histogram

      real (kind=dbl_kind), intent(out), optional :: &
         diameter_limit ! breakup limit on daughter diameter (m); smaller parents do not break

      real (kind=dbl_kind), intent(out), optional :: &
         broken_fraction ! fraction of the breaking parent area that fractures per unit exposure
                         ! (ht15_split and tr25_split; 1 otherwise)

      ! local variables

      integer (kind=int_kind) :: j, k, iter, loop_max_iter

      logical (kind=log_kind):: &
         debug_lognormal

      real (kind=dbl_kind) ::     &
         characteristic_diameter, & ! Characteristic floe diameter
         strain_variance,         & ! Variance of strain field
         prob_sig_strain,         & ! Probability of strain exceeding breaking strain
         omega,                   & ! Angular frequency (rad/s)
         k_wtr,                   & ! Wavenumber in water (1/m)
         lam_strain,              & ! Strain-weighted wavelength [m]
         forcing,                 & ! Significant strain / critical significant strain
         flexural_rigidity,        & ! Flexural rigidity term of dispersion relation
         mass_loading,            & ! Gravity term of dispersion relation
         L,                       & ! Length scale for non-dimensionalising dispersion relation
         del,                     & ! Non-dimensional parameter for dispersion relation
         k_dimless,               & ! Non-dimensional wavenumber for dispersion relation
         f_disp,                  & ! Dispersion relation function
         df_disp,                 & ! Derivative of dispersion relation function
         mean_rad,                & ! Mean of floe radii
         cv,                      & ! Coefficient of variation of floe radii
         lower, upper,            & ! Scaled normal deviates at bin edges
         var_rad,                 & ! Variance of floe radii 
         mu_ln,                   & ! Scale parameter for log-normal distribution
         sigma_ln,                & ! Spread parameter for log-normal distribution 
         sigma2_ln                  ! Variance parameter for log-normal distribution 

      real (kind=dbl_kind), parameter :: &
         youngs_modulus = 5.5e9_dbl_kind, & ! Young's modulus (Williams et al., 2013b)
         poisson_ratio = 0.3_dbl_kind       ! Poisson's ratio (Williams et al., 2013b)

      ! wave_frac_lognormal = 'ht15': coefficients fitted to offline HT15 results.
      ! The mean intercept is fixed at zero and the low-forcing CV is fixed at one.
      real (kind=dbl_kind), parameter :: &
         a_mean = 0.5339650042369873_dbl_kind, & ! strong-forcing mean / strain wavelength
         c_mean = 19.576419439062704_dbl_kind, & ! amplitude of near-onset mean correction
         p_mean = 3.8398489255836954_dbl_kind, & ! decay exponent of mean correction
         cv_inf = 0.3829872764530191_dbl_kind, & ! strong-forcing CV
         r_half = 3.6750547691612505_dbl_kind, & ! forcing at midpoint of CV transition
         hill_n = 5.990822253635682_dbl_kind,  & ! steepness of CV transition
         limit_z_ht15 = 1.2815515655446004_dbl_kind ! breakup limit deviate (90th percentile)

      ! wave_frac_lognormal = 'wisib': coefficients fitted to offline wisib results
      ! (Mokus & Montiel, 2022; default search window). The mean diameter is
      ! exp(ln_a_wisib) * L_c**b_wisib * forcing**c_wisib, with the flexural length
      ! L_c = (flexural_rigidity / (rhow g))**(1/4), and the CV is constant.
      ! The breakup limit is calibrated on wisib end states.
      real (kind=dbl_kind), parameter :: &
         ln_a_wisib = 1.40646534706022_dbl_kind,    & ! log of the mean prefactor (m**(1-b))
         b_wisib    = 0.9864511804458874_dbl_kind,  & ! flexural-length exponent of the mean
         c_wisib    = -0.38231983246864937_dbl_kind, & ! forcing exponent of the mean
         cv_wisib   = 0.39028108567761577_dbl_kind, & ! CV of daughter diameter
         limit_z_wisib = 3.5_dbl_kind                 ! breakup limit deviate

      ! wave_frac_lognormal = 'ht15_split': HT15 daughters split at 1.5 lambda_eps into
      ! fragments and stretches the waves have not broken. Fragments are lognormal with
      ! geometric mean a_split * lambda_eps and a constant sigma of ln d; the broken
      ! fraction of the ice, b(r) = 1 / (1 + (r_b / (r - 1))**n_b), scales the breakup
      ! rate; parents up to limit_lam_split * lambda_eps do not break. Fitted offline to
      ! HT15 (fragment_cut.py, fragment_spread.py) and the limit calibrated against
      ! event-by-event re-breaking (event_calibration.py).
      real (kind=dbl_kind), parameter :: &
         a_split     = 0.5120896174387327_dbl_kind, & ! fragment geometric mean / strain wavelength
         sigma_split = 0.3978134166407309_dbl_kind, & ! sigma of ln(fragment diameter)
         r_b_split   = 1.515554007333731_dbl_kind,  & ! forcing excess at which half the ice breaks
         n_b_split   = 2.4011639946310654_dbl_kind, & ! steepness of the broken fraction
         limit_lam_split = c2                          ! breakup limit / strain wavelength

      ! wave_frac_lognormal = 'tr25_split': the same split form fitted to the thin-elastic-plate
      ! model of Tremblay & Roach (2025) on intact ice (Young's modulus youngs_modulus). Its
      ! forcing r = E_s / E_c uses TR25's own onset, P_c = 0.04, so set critical_probability to
      ! 0.04 (the driver warns otherwise). The limit comes from the same event calibration, but
      ! for TR25 that calibration is poorly constrained (free floes keep breaking into pieces
      ! whose size depends on the floe length, which a parent-independent redistribution cannot
      ! represent), so treat the limit as provisional.
      real (kind=dbl_kind), parameter :: &
         a_tr25     = 0.4717784858031303_dbl_kind, & ! fragment geometric mean / strain wavelength
         sigma_tr25 = 0.26592076837632567_dbl_kind, & ! sigma of ln(fragment diameter)
         r_b_tr25   = 1.2570951360764293_dbl_kind, & ! forcing excess at which half the ice breaks
         n_b_tr25   = 2.7706225098665245_dbl_kind, & ! steepness of the broken fraction
         limit_lam_tr25 = 0.25_dbl_kind               ! breakup limit / strain wavelength

      real (kind=dbl_kind) :: &
         flexural_length, & ! (flexural_rigidity / (rhow g))**(1/4) (m)
         limit_z,         & ! standard normal deviate of the breakup limit
         limit_lam,       & ! breakup limit / strain wavelength (used when > 0)
         broken             ! broken fraction b(r)

      integer (kind=int_kind), parameter :: &
         first_daughter_bin = 2     ! first floe size category retained by the fit

                                        

      real (kind=dbl_kind), dimension(nfreq) :: &
         lam_ice,                   & ! wavelengths (m)
         k_ice,                    & ! wavenumber in ice (1/m)
         E_ice                       ! converts wave energy to strain

      real (kind=dbl_kind), dimension(nx) :: &
         fraclengths

      real (kind=dbl_kind), dimension(nfsd) :: &
         nfsd_tmp,                  & ! PMF of number distribution
         kernel,                    & ! intergral kernel for redistribution
         frachistogram                ! histogram

      character(len=*),parameter :: &
         subname='(wave_frac_lognormal)'


      debug_lognormal = .false.


      ! Terms of the dispersion relation
      mass_loading     = rhoi * hbar / rhow
      flexural_rigidity = youngs_modulus * (hbar**3) / (12.0d0 * (1.0d0 - poisson_ratio**2))

      do j = 1, nfreq
         omega = c2*pi * wavefreq(j)
         ! Open-water dispersion relation
         k_wtr = (c2*pi * wavefreq (j))**2/gravit

         ! Find the roots of the dispersion relation
         L = (flexural_rigidity / (rhow * omega**2))**0.2d0
         del = gravit / (L * omega**2) - mass_loading / L
         ! Newton-Raphson root finding, bracketed to the positive root
         k_dimless = newton_root_dimless(k_wtr*L, del, 1.0d-13, 75)
         if (icepack_warnings_aborted(subname)) return
         k_ice(j) = k_dimless / L
         lam_ice (j) = c2*pi / k_ice(j) ! Wavelength in ice

         ! Converts wave amplitudes to ice wave amplitudes
         ! Assumes full tranmission (eq. 7 from Williams et al., 2013b)
         E_ice (j) = (hbar/c2) * k_ice (j) **2 
      end do

      ! Initialise
      frac_local(:) = c0
      if (present(diameter_limit)) diameter_limit = c0
      if (present(broken_fraction)) broken_fraction = c1

      ! Variance of strain field (eq. 9 of Williamset al., 2013a)
      strain_variance = SUM( E_ice(:)**2 * spec_efreq(:)*dwavefreq(:) )
      if (strain_variance <= c0) return

      ! Probability of strain exceeding breaking strain (eq. 10 of Williamset al., 2013a)
      prob_sig_strain = EXP( -critical_strain**2 / (c2*strain_variance) )

      ! Strain-weighted wavelength, and significant strain relative to the
      ! critical significant strain implied by critical_probability
      lam_strain = SUM( E_ice(:)**2 * spec_efreq(:)*dwavefreq(:) * lam_ice(:) ) / strain_variance
      forcing = c2*SQRT(strain_variance) / (critical_strain*SQRT(-c2/log(critical_probability)))

      ! Daughter diameter moments, converted to radius moments: r = D / 2
      limit_lam = c0
      broken = c1
      if (trim(lognormal_reference) == 'ht15_split') then
         ! arithmetic mean and CV of the fragment lognormal (geometric mean a lambda_eps, sigma)
         mean_rad  = a_split * lam_strain * exp(p5 * sigma_split**2) / c2
         cv        = sqrt(exp(sigma_split**2) - c1)
         limit_z   = c0
         limit_lam = limit_lam_split
         broken    = c1 / (c1 + (r_b_split / max(forcing - c1, puny))**n_b_split)
      elseif (trim(lognormal_reference) == 'tr25_split') then
         mean_rad  = a_tr25 * lam_strain * exp(p5 * sigma_tr25**2) / c2
         cv        = sqrt(exp(sigma_tr25**2) - c1)
         limit_z   = c0
         limit_lam = limit_lam_tr25
         broken    = c1 / (c1 + (r_b_tr25 / max(forcing - c1, puny))**n_b_tr25)
      elseif (trim(lognormal_reference) == 'wisib') then
         flexural_length = (flexural_rigidity / (rhow * gravit))**0.25_dbl_kind
         mean_rad = exp(ln_a_wisib) * flexural_length**b_wisib * forcing**c_wisib / c2
         cv       = cv_wisib
         limit_z  = limit_z_wisib
      elseif (trim(lognormal_reference) == 'ht15') then
         mean_rad = a_mean * lam_strain * (c1 + c_mean * forcing**(-p_mean)) / c2
         cv       = cv_inf + (c1 - cv_inf) / (c1 + (forcing / r_half)**hill_n)
         limit_z  = limit_z_ht15
      else
         call icepack_warnings_add(subname//' ERROR: wave_frac_lognormal must be ht15_split, tr25_split, wisib or ht15')
         call icepack_warnings_setabort(.true.,__FILE__,__LINE__)
         return
      endif
      var_rad  = (cv * mean_rad)**2

      sigma2_ln = log(1.0 + var_rad / mean_rad**2)
      sigma_ln  = sqrt(sigma2_ln)
      mu_ln     = log(mean_rad) - p5 * sigma2_ln
      
      if (prob_sig_strain > critical_probability) then
        
         ! Daughter diameter below which floes do not break further
         if (present(diameter_limit)) then
            if (limit_lam > c0) then
               diameter_limit = limit_lam * lam_strain
            else
               diameter_limit = c2 * exp(mu_ln + limit_z * sigma_ln)
            endif
         endif
         if (present(broken_fraction)) broken_fraction = broken

         ! Number PMF, integrating the PDF over each bin. The survival
         ! function avoids cancellation in the upper tail.
         nfsd_tmp(:) = c0
         lower = (log(floe_rad_l(first_daughter_bin)) - mu_ln) / (sqrt(c2) * sigma_ln)
         do k = first_daughter_bin, nfsd - 1
            upper = (log(floe_rad_h(k)) - mu_ln) / (sqrt(c2) * sigma_ln)
            if (lower >= c0) then
               nfsd_tmp(k) = p5 * (erfc(lower) - erfc(upper))
            else
               nfsd_tmp(k) = p5 * (erfc(-upper) - erfc(-lower))
            endif
            lower = upper
         enddo
         ! Collect overflow in the last bin. Only strictly smaller bins can receive area.
         nfsd_tmp(nfsd) = p5 * erfc(lower)

         ! normalize
         if (SUM(nfsd_tmp) > puny) nfsd_tmp(:) = nfsd_tmp(:) / SUM(nfsd_tmp(:))

         
         ! Compute the integral kernel
         do k = 1, nfsd
            frac_local(k) = floe_rad_c(k) * nfsd_tmp(k)
         end do

         ! ... and normalize
         if (SUM(frac_local) > puny) frac_local(:) = frac_local(:) / SUM(frac_local(:))
         
         ! debug
         if (debug_lognormal) then
            print *, 'DEBUG: wave_frac_lognormal '
            print *, 'prob_sig_strain = ', prob_sig_strain
            print *, 'critical_probability = ', critical_probability
            print *, 'wave_sig_ht = ', c2*SQRT(SUM(spec_efreq(:)*dwavefreq(:)))
            print *, 'hbar = ', hbar
            print *, 'lambda_strain = ', lam_strain
            print *, 'forcing = ', forcing
            print *, 'mean_rad = ', mean_rad
            print *, 'mu_ln = ', mu_ln
            print *, 'frac_local = ', frac_local
            
            write(warnstr,*) subname,'DEBUG: wave_frac_lognormal'
            write(warnstr,*) '   prob_sig_strain = ', prob_sig_strain
            write(warnstr,*) '   critical_probability = ', critical_probability
            write(warnstr,*) '   wave_sig_ht = ', c2*SQRT(SUM(spec_efreq(:)*dwavefreq(:)))
            write(warnstr,*) '   hbar = ', hbar
            call icepack_warnings_add(warnstr)
         endif

      endif

      !-------------------------------------------------------------
      ! Internal functions
      contains
         !-------------------------------------------------------------
         !  Ice-covered dispersion relation (infinite depth)
         !
         !  The dispersion relation consistents of a flexural and intertial terms
         !  A dissipation term (such as Robinson and Palmer, 1990) is neglected as it is 
         !  assumed that the incoming wave field has already experienced attenuation 
         !  from the ice.
         !
         !  References:
         !
         !   Fox, C., & Squire, V. A. (1994). 
         !   On the oblique reflexion and transmission of ocean waves from shore fast sea ice. 
         !   Philosophical Transactions of the Royal Society London A, 347, 185–218. https://doi.org/10.1098/rsta.1994.0044
         !
         !  authors: 2016 Luke Bennetts, University of Adelaide
         !           2026 Noah Day, University of Melbourne

         function fn_DispRel_ice_inf(dum_k) result(fval)
            real(kind=8), intent(in) :: dum_k
            real(kind=8) :: fval

            ! Uses the local variables from the parent scope
            fval = dum_k**5 + del*dum_k - 1d0
         end function fn_DispRel_ice_inf

         function fn_df_DispRel_ice_inf(dum_k) result(dfval)
            real(kind=8), intent(in) :: dum_k
            real(kind=8) :: dfval

            dfval = 5d0*dum_k**4 + del
         end function fn_df_DispRel_ice_inf
         !-------------------------------------------------------------
         !  Newton-Raphson root finder for the dispersion relation
         !  Williams et al., (2013)
         !  The equation has one positive root. Newton steps are kept inside
         !  a bracket around it, with bisection when a step would leave it.
         function newton_root_dimless(k0, del, tol, maxiter) result(root)
            implicit none
            real(dbl_kind), intent(in) :: k0, del, tol
            integer, intent(in) :: maxiter
            real(dbl_kind) :: root, k, k_new, f, df, k_lo, k_hi
            integer :: iter

            k_lo = c0
            k_hi = max(c1, abs(min(c0, del))**0.25_dbl_kind + c1)
            k = min(max(k0, puny), k_hi)

            do iter = 1, maxiter
               f  = k**5 + del*k - 1.0d0
               df = 5.0d0*k**4 + del

               if (abs(f) < tol) then
                     root = k
                     return
               end if

               if (f > c0) then
                     k_hi = k
               else
                     k_lo = k
               end if

               k_new = p5 * (k_lo + k_hi)
               if (df > c0) then
                     if (k - f/df > k_lo .and. k - f/df < k_hi) k_new = k - f/df
               end if

               k = k_new
            end do

            call icepack_warnings_add(subname//' ERROR: ice dispersion solver did not converge')
            call icepack_warnings_setabort(.true.,__FILE__,__LINE__)
            root = k
         end function


      end subroutine wave_frac_lognormal


!=======================================================================

      end module icepack_wavefracspec

!=======================================================================


