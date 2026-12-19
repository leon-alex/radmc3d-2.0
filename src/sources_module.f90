module sources_module
  use rtglobal_module
  use amrray_module
  use dust_module
  use lines_module
  use gascontinuum_module
  use stars_module
  use ioput_module
  use userdef_module
  use mathroutines_module
  use montecarlo_module
  use constants_module
  !
  ! Basic variables
  !
  integer :: sources_nrfreq,sources_align_munr
  logical :: sources_secondorder,sources_catch_doppler_line
  logical :: sources_interpol_jnu=.true.
  logical :: sources_localobserver=.false.  
  double precision :: sources_observer_position(1:3)
  !
  ! Some basic arrays
  !
  double precision, allocatable :: sources_frequencies(:)
  double precision, allocatable :: sources_bplanck_pref(:),sources_hnu_over_k(:)
  double precision, allocatable :: sources_dustdens(:),sources_dusttemp(:)
  double precision, allocatable :: sources_dustkappa_a(:,:),sources_dustkappa_s(:,:)
  double precision, allocatable :: sources_dustkappa_tot(:,:)
  double precision, allocatable :: sources_alpha_a(:),sources_alpha_s(:)
  !
  ! First-order cell-level (alp, src) cache for fast continuum ray-tracing
  !
  logical :: sources_cache_active = .false.
  logical :: sources_cache_2daniso = .false.
  logical :: sources_cache_alp_only = .false.
  integer :: sources_cache_inu0 = 0, sources_cache_inu1 = 0, sources_cache_nst = 0
  double precision, allocatable :: sources_cache_alp(:,:)
  double precision, allocatable :: sources_cache_alpmax(:)
  double precision, allocatable :: sources_cache_src(:,:,:)
  !
  ! Cross-channel cache metadata for Doppler-catching vertex arrays
  !
  logical :: sources_vert_dc_valid = .false.
  double precision :: sources_vert_dc_dir(1:3) = 0.d0
  integer, allocatable :: sources_vert_dc_nact(:)
  integer, allocatable :: sources_vert_dc_lines(:,:)
  !
  ! Arrays for the aligned grains mode
  !
  double precision, allocatable :: sources_align_mu(:)
  double precision, allocatable :: sources_align_orth(:,:,:),sources_align_para(:,:,:)
  !
  !    Arrays for templates of stellar source spectra
  !
  double precision, allocatable :: sources_stellarsrc_templates(:,:)
  !
  !    Arrays for the second order integration with corner vertices
  !
  !    NOTE: snu either means S_nu (source function) or j_nu (emissivity)
  !          depending on the setting of sources_interpol_jnu.
  !
  double precision, allocatable :: sources_vertex_snu(:,:)
  double precision, allocatable :: sources_vertex_anu(:)
  double precision, allocatable :: sources_cell_snu(:,:)
  double precision, allocatable :: sources_cell_anu(:)
  !
  !    Multi-wavelength batched vertex cache for 2nd-order / Doppler-catching cubes
  !
  logical :: sources_vertex_multi_active = .false.
  logical :: sources_vertex_cont_zero    = .false.
  integer :: sources_vertex_multi_inu0   = 0
  integer :: sources_vertex_multi_inu1   = 0
  integer :: sources_vertex_multi_nst    = 0
  double precision, allocatable :: sources_vertex_snu_m(:,:,:)
  double precision, allocatable :: sources_vertex_anu_m(:,:)
  double precision, allocatable :: sources_vertex_anumax(:)
  !
  !    Arrays for doppler catching algorithm
  !
  double precision, allocatable :: sources_vertex_doppler(:)
  double precision, allocatable :: sources_vertex_turb(:)
  double precision, allocatable :: sources_vertex_temp(:)
  double precision, allocatable :: sources_cell_lorentz(:),sources_vertex_lorentz(:)
  double precision, allocatable :: sources_vertex_line_nup(:,:)
  double precision, allocatable :: sources_vertex_line_ndown(:,:)
  double precision, allocatable :: sources_cell_doppler(:)
!  double precision, allocatable :: sources_cell_turb(:)
!  double precision, allocatable :: sources_cell_temp(:)
  double precision, allocatable :: sources_cell_line_nup(:,:)
  double precision, allocatable :: sources_cell_line_ndown(:,:)
  integer :: sources_vertex_lines_nractivetot=0
  !
  double precision :: sources_local_doppler_curr,sources_local_turb_curr,sources_local_temp_curr
  double precision, allocatable :: sources_local_line_nup_curr(:)
  double precision, allocatable :: sources_local_line_ndown_curr(:)
  !
  double precision :: sources_local_doppler_prev,sources_local_turb_prev,sources_local_temp_prev
  double precision, allocatable :: sources_local_line_nup_prev(:)
  double precision, allocatable :: sources_local_line_ndown_prev(:)
  !
  double precision :: sources_local_doppler_end,sources_local_turb_end,sources_local_temp_end
  double precision, allocatable :: sources_local_line_nup_end(:)
  double precision, allocatable :: sources_local_line_ndown_end(:)
  !
  !$OMP THREADPRIVATE(sources_local_doppler_curr,sources_local_turb_curr,sources_local_temp_curr)
  !$OMP THREADPRIVATE(sources_local_line_nup_curr,sources_local_line_ndown_curr)
  !$OMP THREADPRIVATE(sources_local_doppler_prev,sources_local_turb_prev,sources_local_temp_prev)
  !$OMP THREADPRIVATE(sources_local_line_nup_prev,sources_local_line_ndown_prev)
  !$OMP THREADPRIVATE(sources_local_doppler_end,sources_local_turb_end,sources_local_temp_end)
  !$OMP THREADPRIVATE(sources_local_line_nup_end,sources_local_line_ndown_end)
  !
  ! Tiny thread-local direct-mapped cache for on-the-fly non-LTE populations (lines_mode = -3, -4)
  ! (256 slots per thread -> ~60 KB L1/L2-hot; preserves low-memory on-the-fly semantics while
  !  eliminating redundant LVG solves across neighboring camera pixels)
  !
  integer, parameter, private :: OTF_CACHE_SLOTS = 2048
  integer, private :: sources_otf_cache_gen = 0
  integer, private :: otf_gen_loc = -1
  integer, private :: otf_mode_loc = 0
  integer, allocatable, private :: otf_cell_loc(:)
  double precision, allocatable, private :: otf_pop_loc(:,:,:)
  !$OMP THREADPRIVATE(otf_gen_loc,otf_mode_loc,otf_cell_loc,otf_pop_loc)

contains

!-------------------------------------------------------------------
!                   INITIALIZE THE SOURCES MODULE
!-------------------------------------------------------------------
subroutine sources_init(nrfreq,frequencies,secondorder,doppcatch)
  implicit none
  integer :: nrfreq
  logical :: secondorder,doppcatch,havealignopac
  integer :: ierr,inu,ispec,itempl,iinu,imu
  double precision :: temp,eps,orth,para
  double precision :: frequencies(nrfreq)
  !
  ! Memorize nr of frequencies and order
  !
  sources_nrfreq             = nrfreq
  sources_secondorder        = secondorder
  sources_catch_doppler_line = doppcatch
  !
  ! Allocate the sources_frequencies array
  !
  if(allocated(sources_frequencies)) deallocate(sources_frequencies)
  allocate(sources_frequencies(1:sources_nrfreq),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR in sources module: Could not allocate sources_frequencies() array'
     stop
  endif
  sources_frequencies(1:nrfreq) = frequencies(1:nrfreq)
  if(allocated(sources_bplanck_pref)) deallocate(sources_bplanck_pref)
  if(allocated(sources_hnu_over_k)) deallocate(sources_hnu_over_k)
  allocate(sources_bplanck_pref(1:sources_nrfreq),sources_hnu_over_k(1:sources_nrfreq),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR in sources module: Could not allocate Planck precompute arrays'
     stop
  endif
  do inu=1,sources_nrfreq
     sources_bplanck_pref(inu) = 1.47455d-47 * frequencies(inu) * frequencies(inu) * frequencies(inu)
     sources_hnu_over_k(inu)   = 4.7989d-11 * frequencies(inu)
  enddo
  if(rt_incl_gascont) then
     call gascont_prep_freq(sources_nrfreq,sources_frequencies)
  endif
  call sources_clear_cell_cache()
  call sources_invalidate_vertex_cache()
  !
  ! Allocate the arrays for the dust 
  !
  if(rt_incl_dust) then
     allocate(sources_dustdens(1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dustdens() array'
        stop
     endif
     allocate(sources_dusttemp(1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dusttemp() array'
        stop
     endif
     allocate(sources_dustkappa_a(1:nrfreq,1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dustkappa_a()'
        stop 
     endif
     allocate(sources_dustkappa_s(1:nrfreq,1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dustkappa_s()'
        stop 
     endif
     allocate(sources_dustkappa_tot(1:nrfreq,1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_dustkappa_tot()'
        stop
     endif
     allocate(sources_alpha_a(1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_alpha_a()'
        stop 
     endif
     allocate(sources_alpha_s(1:dust_nr_species),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate sources_alpha_s()'
        stop 
     endif
     !
     ! Get the dust opacities 
     !
     temp    = 100.d0     ! Arbitrary temperature...
     do inu=1,nrfreq
        do ispec=1,dust_nr_species
           sources_dustkappa_a(inu,ispec) =    &
                find_dust_kappa_interpol(sources_frequencies(inu),ispec,temp,1,0,0)
           sources_dustkappa_s(inu,ispec) =    &
                find_dust_kappa_interpol(sources_frequencies(inu),ispec,temp,0,1,0)
        enddo
     enddo
     !
     ! If scattering_mode is 0, then put kappa_s to zero
     ! 
     if(scattering_mode.eq.0) then
!        write(stdo,*) 'In Sources initialization: found that scattering_mode==0, so putting kappa_scat=0.'
        do inu=1,sources_nrfreq
           do ispec=1,dust_nr_species
              sources_dustkappa_s(inu,ispec) = 0.d0
           enddo
        enddo
     endif
     do ispec=1,dust_nr_species
        do inu=1,sources_nrfreq
           sources_dustkappa_tot(inu,ispec) = sources_dustkappa_a(inu,ispec) + sources_dustkappa_s(inu,ispec)
        enddo
     enddo
     !
     ! Grain alignment mode
     !
     if(alignment_mode.ne.0) then
        !
        ! Do a few checks for grain alignment mode
        !
        if(rt_incl_lines) then
           write(stdo,*) 'ERROR: If alignment_mode is switched on, then gas lines are incompatible...'
           stop
        endif
        if(.not.allocated(grainalign_dir)) then
           write(stdo,*) 'ERROR: If alignment_mode.ne.0 then the alignment vector ', &
                'field must be read. Appears to be a bug in the code.'
           stop
        endif
        if(align_munr.eq.0) then
           write(stdo,*) 'ERROR: If alignment_mode.ne.0 then align_munr ', &
                'must be larger than 0. Appears to be a bug in the code.'
           stop
        endif
        if(.not.allocated(align_mui_grid)) then
           write(stdo,*) 'ERROR: If alignment_mode.ne.0 then a global align_mui_grid ', &
                'must be present. Appears to be a bug in the code.'
           stop
        endif
        havealignopac = .false.
        do ispec=1,dust_nr_species
           if(associated(dust_kappa_arrays(ispec)%alignmu)) then
              havealignopac = .true.
           endif
        enddo
        if(.not.havealignopac) then
           write(stdo,*) 'ERROR: If alignment_mode.ne.0 then at least one of the ', &
                'dust opacities must be accompanied by a file dustkapalignfact_*.inp ', &
                'which sets the strength and shape of the alignment effect.'
           stop
        endif
        !
        ! Allocate the global alignfact arrays
        !
        sources_align_munr = align_munr
        if(allocated(sources_align_mu)) deallocate(sources_align_mu)
        if(allocated(sources_align_orth)) deallocate(sources_align_orth)
        if(allocated(sources_align_para)) deallocate(sources_align_para)
        allocate(sources_align_mu(sources_align_munr))
        allocate(sources_align_orth(sources_align_munr,sources_nrfreq,dust_nr_species))
        allocate(sources_align_para(sources_align_munr,sources_nrfreq,dust_nr_species))
        !
        ! Now fill these arrays
        !
        sources_align_mu(:) = align_mui_grid(:)
        do ispec=1,dust_nr_species
           do inu=1,nrfreq
              do imu=1,sources_align_munr
                 call find_dust_alignfact_interpol(sources_frequencies(inu), &
                      sources_align_mu(imu),ispec,1,0,.true.,orth,para)
                 sources_align_orth(imu,inu,ispec) = orth
                 sources_align_para(imu,inu,ispec) = para
              enddo
           enddo
        enddo
     endif
  endif
  !
  ! If we wish to do second order integration of the formal transfer equation,
  ! then we must set up the vertex grid (corner-based grid), or at least
  ! check that it is set up.
  !
  if(sources_secondorder) then
     !
     ! Set up the corner vertex grid
     !
     if(.not.allocated(amr_vertex_cells)) then
        write(stdo,*) 'Setting up the vertices (cell corners) for second order transfer...'
        call amr_set_up_vertices()
        !#########################
        !#########################
        ! MAYBE THERE IS A BUG HERE: WE MUST MAKE A SPECIAL TREATMENT OF THE MIDPLANE IF MIRROR SYMMETRY IS PRESENT.
        ! THIS CAN ONLY EASILY BE FIXED INSIDE AMR_SET_UP_VERTICES VIA AN OPTIONAL ARGUMENT
        ! HOWEVER, THIS IS ONLY A MINOR PROBLEM, SINCE SRC/ALP REMAINS CORRECT; ONLY THE OPACITY OF THE CELL IS SMALLER
        !#########################
        !#########################
     endif
     !
     ! Allocate the j_nu and alpha_nu arrays at the vertices. Note that
     ! it would take presumably too much memory to store the entire
     ! jnu(inu,ivert) array. So we store just one frequency at a time.
     ! This means also that this works only in the one-wavelength-at-
     ! a-time raytracing mode.
     !
     if(.not.allocated(sources_vertex_snu))                    &
          allocate(sources_vertex_snu(1:amr_nr_vertices_max,1:4))
     if(.not.allocated(sources_vertex_anu))                    &
          allocate(sources_vertex_anu(1:amr_nr_vertices_max))
     if(.not.allocated(sources_cell_snu))                      &
          allocate(sources_cell_snu(1:amr_nr_vertices_max,1:4))
     if(.not.allocated(sources_cell_anu))                      &
          allocate(sources_cell_anu(1:amr_nr_vertices_max))
     !
     ! If we want to do doppler-catching of lines, then we must allocate
     ! further arrays
     !
     if(sources_catch_doppler_line) then
        if(.not.allocated(sources_vertex_doppler))                    &
             allocate(sources_vertex_doppler(1:amr_nr_vertices_max))
        if(.not.allocated(sources_cell_doppler))                    &
             allocate(sources_cell_doppler(1:amr_nrleafs_max))
        if(.not.allocated(sources_vertex_turb))                    &
             allocate(sources_vertex_turb(1:amr_nr_vertices_max))
!        if(.not.allocated(sources_cell_turb))                    &
!             allocate(sources_cell_turb(1:amr_nrleafs_max))
        if(.not.allocated(sources_vertex_temp))                    &
             allocate(sources_vertex_temp(1:amr_nr_vertices_max))
        ! The Voigt hook runs on cell workers, which may never trace those rays.
        if((lines_profile.eq.1).and.(.not.allocated(sources_cell_lorentz))) &
             allocate(sources_cell_lorentz(amr_nrleafs_max),sources_vertex_lorentz(amr_nr_vertices_max))
!        if(.not.allocated(sources_cell_temp))                    &
!             allocate(sources_cell_temp(1:amr_nrleafs_max))
     endif
     !
  endif
  !
  ! Allocate arrays for the stellar source templates, and
  ! map the templates onto these frequencies
  !
  if(stellarsrc_nrtemplates.gt.0) then
     allocate(sources_stellarsrc_templates(1:sources_nrfreq,1:stellarsrc_nrtemplates),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in sources module: Could not allocate stellarsrc templates.'
        stop
     endif
     do itempl=1,stellarsrc_nrtemplates
        do inu=1,sources_nrfreq
           call hunt(freq_nu,freq_nr,sources_frequencies(inu),iinu)
           if(sources_frequencies(inu).eq.freq_nu(1)) then
              sources_stellarsrc_templates(inu,itempl) = stellarsrc_templates(1,itempl)
           elseif(sources_frequencies(inu).eq.freq_nu(freq_nr)) then
              sources_stellarsrc_templates(inu,itempl) = stellarsrc_templates(freq_nr,itempl)
           elseif((iinu.lt.1).or.(iinu.ge.freq_nr)) then
              sources_stellarsrc_templates(inu,itempl) = 0.d0
           else
              eps = ( sources_frequencies(inu) - freq_nu(iinu) ) / &
                    ( freq_nu(iinu+1) - freq_nu(iinu) )
              if((eps.lt.0.d0).or.(eps.gt.1.d0)) stop 674
              sources_stellarsrc_templates(inu,itempl) = &
                   (1.d0-eps)*stellarsrc_templates(iinu,itempl) + &
                          eps*stellarsrc_templates(iinu+1,itempl)
           endif
        enddo
     enddo
  endif
end subroutine sources_init

!-------------------------------------------------------------------
!                     PARTIAL CLEANUP SOURCES
!-------------------------------------------------------------------
subroutine sources_partial_cleanup()
  implicit none
  call sources_clear_cell_cache()
  call sources_clear_vertex_multi()
  if(allocated(sources_bplanck_pref)) deallocate(sources_bplanck_pref)
  if(allocated(sources_hnu_over_k)) deallocate(sources_hnu_over_k)
  if(allocated(sources_dustdens)) deallocate(sources_dustdens)
  if(allocated(sources_dusttemp)) deallocate(sources_dusttemp)
  if(allocated(sources_dustkappa_a)) deallocate(sources_dustkappa_a)
  if(allocated(sources_dustkappa_s)) deallocate(sources_dustkappa_s)
  if(allocated(sources_dustkappa_tot)) deallocate(sources_dustkappa_tot)
  if(allocated(sources_alpha_a)) deallocate(sources_alpha_a)
  if(allocated(sources_alpha_s)) deallocate(sources_alpha_s)
  if(allocated(sources_align_mu)) deallocate(sources_align_mu)
  if(allocated(sources_align_orth)) deallocate(sources_align_orth)
  if(allocated(sources_align_para)) deallocate(sources_align_para)
  if(allocated(sources_stellarsrc_templates)) deallocate(sources_stellarsrc_templates)
end subroutine sources_partial_cleanup

!-------------------------------------------------------------------
!         CLEAR FIRST-ORDER CELL SOURCE/ALPHA CACHE
!-------------------------------------------------------------------
subroutine sources_clear_cell_cache()
  implicit none
  sources_cache_active   = .false.
  sources_cache_2daniso  = .false.
  sources_cache_alp_only = .false.
  sources_cache_inu0     = 0
  sources_cache_inu1     = 0
  sources_cache_nst      = 0
  if(allocated(sources_cache_alp)) deallocate(sources_cache_alp)
  if(allocated(sources_cache_alpmax)) deallocate(sources_cache_alpmax)
  if(allocated(sources_cache_src)) deallocate(sources_cache_src)
end subroutine sources_clear_cell_cache

!-------------------------------------------------------------------
!         INVALIDATE DOPPLER-CATCHING VERTEX CACHE
!-------------------------------------------------------------------
subroutine sources_invalidate_vertex_cache()
  implicit none
  sources_vert_dc_valid = .false.
  sources_otf_cache_gen = sources_otf_cache_gen + 1
  if(allocated(sources_vert_dc_nact)) deallocate(sources_vert_dc_nact)
  if(allocated(sources_vert_dc_lines)) deallocate(sources_vert_dc_lines)
  call sources_clear_vertex_multi()
end subroutine sources_invalidate_vertex_cache

!-------------------------------------------------------------------
!         CLEAR MULTI-WAVELENGTH 2ND-ORDER VERTEX CACHE
!-------------------------------------------------------------------
subroutine sources_clear_vertex_multi()
  implicit none
  sources_vertex_multi_active = .false.
  sources_vertex_cont_zero    = .false.
  sources_vertex_multi_inu0   = 0
  sources_vertex_multi_inu1   = 0
  sources_vertex_multi_nst    = 0
  if(allocated(sources_vertex_snu_m)) deallocate(sources_vertex_snu_m)
  if(allocated(sources_vertex_anu_m)) deallocate(sources_vertex_anu_m)
  if(allocated(sources_vertex_anumax)) deallocate(sources_vertex_anumax)
end subroutine sources_clear_vertex_multi

!-------------------------------------------------------------------
!         CHECK IF ACTIVE LINES MATCH DOPPLER-CATCH VERTEX CACHE
!-------------------------------------------------------------------
logical function sources_vertex_dc_matches_active()
  implicit none
  integer :: ispec, il, nact
  sources_vertex_dc_matches_active = .false.
  if(.not.sources_vert_dc_valid) return
  if(.not.allocated(sources_vert_dc_nact)) return
  if(size(sources_vert_dc_nact).ne.lines_nr_species) return
  do ispec=1,lines_nr_species
     if(sources_vert_dc_nact(ispec).ne.active_nrlines(ispec)) return
  enddo
  if(allocated(sources_vert_dc_lines)) then
     do ispec=1,lines_nr_species
        nact = active_nrlines(ispec)
        do il=1,nact
           if(sources_vert_dc_lines(il,ispec).ne.active_lines(il,ispec)) return
        enddo
     enddo
  endif
  sources_vertex_dc_matches_active = .true.
end function sources_vertex_dc_matches_active

!-------------------------------------------------------------------
!       MAX WAVELENGTHS FITTING IN 128 MB FIRST-ORDER CELL CACHE
!-------------------------------------------------------------------
integer function sources_cell_cache_max_nf(inclstokes,tracemode)
  implicit none
  logical, intent(in) :: inclstokes
  integer, intent(in) :: tracemode
  integer :: nst
  integer(kind=8) :: denom, nf_max
  logical :: alp_only
  !
  sources_cell_cache_max_nf = 0
  if(sources_secondorder) return
  if(alignment_mode.ne.0) return
  if(rt_incl_lines) return
  if(rt_incl_userdef_srcalp) return
  if((tracemode.ne.1).and.(tracemode.gt.-2)) return
  alp_only = (tracemode.le.-2)
  if(nrcellsmax.le.0) return
  if(alp_only) then
     nst = 0
  elseif(dust_2daniso.and.(scattering_mode.ge.1)) then
     nst = 1
  elseif(inclstokes) then
     nst = 4
  else
     nst = 1
  endif
  denom  = int(nrcellsmax,8) * int(1 + nst, 8)
  nf_max = 16000000_8 / max(1_8, denom)
  if(nf_max.gt.1000000_8) nf_max = 1000000_8
  sources_cell_cache_max_nf = int(nf_max)
end function sources_cell_cache_max_nf


!-------------------------------------------------------------------
!       BUILD FIRST-ORDER CELL CACHE FOR CONTINUUM RAY-TRACING
!-------------------------------------------------------------------
subroutine sources_build_cell_cache(inu0,inu1,inclstokes,tracemode)
  implicit none
  !GCC$ builtin (exp) attributes simd (notinbranch) if('x86_64')
  integer, intent(in) :: inu0,inu1,tracemode
  logical, intent(in) :: inclstokes
  integer :: nf_c, nst, icell, idx, ispec, k, inu, itemplate, ierr
  logical :: alp_only, have_bpl, is_2daniso
  integer(kind=8) :: nwords
  double precision :: dd, dt, prev_dt, invT, xx, invalp, sd
  double precision, parameter :: explargest = 709.78271d0
  double precision, allocatable :: alp_c(:), src_c(:,:), bpl_buf(:)
  !
  sources_cache_active  = .false.
  sources_cache_2daniso = .false.
  !
  ! Eligibility checks: 1st-order continuum without position/direction dependence
  ! (plus partial alp + thermal j_nu cache for 2D axisymmetric scattering)
  !
  if(sources_secondorder) return
  if(alignment_mode.ne.0) return
  if(rt_incl_lines) return
  if(rt_incl_userdef_srcalp) return
  if((tracemode.ne.1).and.(tracemode.gt.-2)) return
  alp_only   = (tracemode.le.-2)
  is_2daniso = (.not.alp_only).and.dust_2daniso.and.(scattering_mode.ge.1)
  !
  nf_c = inu1 - inu0 + 1
  if(nf_c.lt.1) return
  if(alp_only) then
     nst = 0
  elseif(is_2daniso) then
     nst = 1
  elseif(inclstokes) then
     nst = 4
  else
     nst = 1
  endif
  !
  ! Cap cache memory at ~128 MB (16M doubles)
  !
  nwords = int(nrcellsmax,8) * int(nf_c,8) * int(1 + nst, 8)
  if(nwords.gt.16000000_8) return
  !
  ! Allocate / reuse cache buffers
  !
  if(allocated(sources_cache_alp)) then
     if((size(sources_cache_alp,1).ne.nf_c).or.(size(sources_cache_alp,2).ne.nrcellsmax)) then
        deallocate(sources_cache_alp)
     endif
  endif
  if(.not.allocated(sources_cache_alp)) then
     allocate(sources_cache_alp(1:nf_c,1:nrcellsmax),STAT=ierr)
     if(ierr.ne.0) return
  endif
  if(allocated(sources_cache_alpmax)) then
     if(size(sources_cache_alpmax).ne.nrcellsmax) then
        deallocate(sources_cache_alpmax)
     endif
  endif
  if(.not.allocated(sources_cache_alpmax)) then
     allocate(sources_cache_alpmax(1:nrcellsmax),STAT=ierr)
     if(ierr.ne.0) then
        deallocate(sources_cache_alp)
        return
     endif
  endif
  if(.not.alp_only) then
     if(allocated(sources_cache_src)) then
        if((size(sources_cache_src,1).ne.nf_c).or.(size(sources_cache_src,2).ne.nst).or. &
           (size(sources_cache_src,3).ne.nrcellsmax)) then
           deallocate(sources_cache_src)
        endif
     endif
     if(.not.allocated(sources_cache_src)) then
        allocate(sources_cache_src(1:nf_c,1:nst,1:nrcellsmax),STAT=ierr)
        if(ierr.ne.0) then
           deallocate(sources_cache_alp)
           return
        endif
     endif
  endif
  !
  ! Populate cache in parallel across all active cells
  !
  !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(icell,idx,ispec,k,inu,itemplate,dd,dt,prev_dt, &
  !$OMP& invT,xx,invalp,sd,have_bpl,alp_c,src_c,bpl_buf)
  allocate(alp_c(1:nf_c),bpl_buf(1:nf_c))
  if(.not.alp_only) then
     allocate(src_c(1:nf_c,1:nst))
  else
     allocate(src_c(1:nf_c,1:1))
  endif
  !$OMP DO SCHEDULE(GUIDED)
  do icell=1,nrcells
     if(amr_tree_present) then
        idx = cellindex(icell)
     else
        idx = icell
     endif
     alp_c(1:nf_c) = 0.d0
     if(.not.alp_only) then
        src_c(1:nf_c,1:nst) = 0.d0
     else
        src_c(1:nf_c,1) = 0.d0
     endif
     !
     ! Dust extinction and thermal/scattering emission
     !
     if(rt_incl_dust) then
        have_bpl = .false.
        prev_dt  = -1.d0
        do ispec=1,dust_nr_species
           dd = dustdens(ispec,idx)
           if(dd.le.0.d0) cycle
           do k=1,nf_c
              inu = inu0 + k - 1
              alp_c(k) = alp_c(k) + dd * sources_dustkappa_tot(inu,ispec)
           enddo
           if(.not.alp_only) then
              dt = dusttemp(ispec,idx)
              if(dt.gt.0.d0) then
                 if((.not.have_bpl).or.(dt.ne.prev_dt)) then
                    invT = 1.d0 / dt
                    !$OMP SIMD PRIVATE(k,inu,xx)
                    do k=1,nf_c
                       inu = inu0 + k - 1
                       xx  = sources_hnu_over_k(inu) * invT
                       bpl_buf(k) = merge(0.d0, &
                            sources_bplanck_pref(inu) / (exp(min(xx, explargest)) - 1.d0) + 1.d-290, &
                            xx.gt.explargest)
                    enddo
                    prev_dt  = dt
                    have_bpl = .true.
                 endif
                 do k=1,nf_c
                    inu = inu0 + k - 1
                    src_c(k,1) = src_c(k,1) + (dd * sources_dustkappa_a(inu,ispec)) * bpl_buf(k)
                 enddo
              endif
           endif
        enddo
        if((.not.alp_only).and.(.not.is_2daniso).and.(scattering_mode.ge.1)) then
           if(camera_mcscat_monochromatic) then
              src_c(1,1:nst) = src_c(1,1:nst) + mcscat_scatsrc_iquv(1,idx,1:nst,mcscat_current_dir)
           else
              do k=1,nf_c
                 inu = inu0 + k - 1
                 src_c(k,1:nst) = src_c(k,1:nst) + mcscat_scatsrc_iquv(inu,idx,1:nst,mcscat_current_dir)
              enddo
           endif
        endif
     endif
     !
     ! Continuous stellar sources
     !
     if((.not.alp_only).and.(incl_stellarsrc.ne.0)) then
        do itemplate=1,stellarsrc_nrtemplates
           sd = stellarsrc_dens(itemplate,idx)
           if(sd.eq.0.d0) cycle
           do k=1,nf_c
              inu = inu0 + k - 1
              src_c(k,1) = src_c(k,1) + sd * sources_stellarsrc_templates(inu,itemplate)
           enddo
        enddo
     endif
     !
     ! Gas continuum (free-free)
     !
     if(rt_incl_gascont) then
        call gascont_addto_jnu_alpnu(idx,nf_c,1,nf_c,sources_frequencies(inu0:inu1), &
             src_c(:,1),alp_c(:),precomp_off=inu0-1)
     endif
     !
     ! Store alpha, max(alpha) for fast optically-thin ray-stepping, and S_nu
     !
     if(minval(alp_c(1:nf_c)).lt.0.d0) stop 7329
     sources_cache_alpmax(idx)     = maxval(alp_c(1:nf_c))
     sources_cache_alp(1:nf_c,idx) = alp_c(1:nf_c)
     if(.not.alp_only) then
        if(is_2daniso) then
           do k=1,nf_c
              sources_cache_src(k,1,idx) = src_c(k,1)
           enddo
        elseif(nst.eq.1) then
           do k=1,nf_c
              sources_cache_src(k,1,idx) = src_c(k,1) / (alp_c(k) + 1.d-199)
           enddo
        else
           do k=1,nf_c
              invalp = 1.d0 / (alp_c(k) + 1.d-199)
              sources_cache_src(k,1,idx) = src_c(k,1) * invalp
              sources_cache_src(k,2,idx) = src_c(k,2) * invalp
              sources_cache_src(k,3,idx) = src_c(k,3) * invalp
              sources_cache_src(k,4,idx) = src_c(k,4) * invalp
           enddo
        endif
     endif
  enddo
  !$OMP END DO
  deallocate(alp_c,src_c,bpl_buf)
  !$OMP END PARALLEL
  !
  sources_cache_inu0     = inu0
  sources_cache_inu1     = inu1
  sources_cache_nst      = nst
  sources_cache_alp_only = alp_only
  if(is_2daniso) then
     sources_cache_2daniso = .true.
     sources_cache_active  = .false.
  else
     sources_cache_2daniso = .false.
     sources_cache_active  = .true.
  endif
end subroutine sources_build_cell_cache

!-------------------------------------------------------------------
!                         CLEANUP SOURCES
!-------------------------------------------------------------------
subroutine sources_cleanup()
  implicit none
  !
  ! Call the partial cleanup
  !
  call sources_partial_cleanup()
  !
  ! Deallocate the frequency array
  !
  if(allocated(sources_frequencies)) deallocate(sources_frequencies)
  sources_nrfreq = 0
  !
  ! ...Any vertex grid arrays for the sources module
  !
  if(allocated(sources_vertex_snu)) deallocate(sources_vertex_snu)
  if(allocated(sources_vertex_anu)) deallocate(sources_vertex_anu)
  if(allocated(sources_cell_snu)) deallocate(sources_cell_snu)
  if(allocated(sources_cell_anu)) deallocate(sources_cell_anu)
  !
  ! ...Any doppler catching stuff
  !
  if(allocated(sources_vertex_doppler)) deallocate(sources_vertex_doppler)
  if(allocated(sources_cell_doppler)) deallocate(sources_cell_doppler)
  if(allocated(sources_vertex_turb)) deallocate(sources_vertex_turb)
!  if(allocated(sources_cell_turb)) deallocate(sources_cell_turb)
  if(allocated(sources_vertex_temp)) deallocate(sources_vertex_temp)
  if(allocated(sources_cell_lorentz)) deallocate(sources_cell_lorentz,sources_vertex_lorentz)
!  if(allocated(sources_cell_temp)) deallocate(sources_cell_temp)
  if(allocated(sources_vertex_line_nup)) deallocate(sources_vertex_line_nup)
  if(allocated(sources_vertex_line_ndown)) deallocate(sources_vertex_line_ndown)
  if(allocated(sources_cell_line_nup)) deallocate(sources_cell_line_nup)
  if(allocated(sources_cell_line_ndown)) deallocate(sources_cell_line_ndown)
  call sources_invalidate_vertex_cache()
  !$OMP PARALLEL
  if(allocated(sources_local_line_nup_curr)) deallocate(sources_local_line_nup_curr)
  if(allocated(sources_local_line_ndown_curr)) deallocate(sources_local_line_ndown_curr)
  if(allocated(sources_local_line_nup_prev)) deallocate(sources_local_line_nup_prev)
  if(allocated(sources_local_line_ndown_prev)) deallocate(sources_local_line_ndown_prev)
  if(allocated(sources_local_line_nup_end)) deallocate(sources_local_line_nup_end)
  if(allocated(sources_local_line_ndown_end)) deallocate(sources_local_line_ndown_end)
  if(allocated(otf_cell_loc)) deallocate(otf_cell_loc)
  if(allocated(otf_pop_loc)) deallocate(otf_pop_loc)
  otf_gen_loc  = -1
  otf_mode_loc = 0
  !$OMP END PARALLEL
  !
  ! Stellar source templates
  !
  if(allocated(sources_stellarsrc_templates)) deallocate(sources_stellarsrc_templates)
end subroutine sources_cleanup

!-------------------------------------------------------------------
!           COMPUTE AND STORE POPULATIONS IN GLOBAL ARRAY
!-------------------------------------------------------------------
subroutine lines_compute_and_store_local_populations(action)
  implicit none
  integer :: action,index,ierr,ilevsub,ilevel,ispec,icell
  integer, allocatable :: ilevmax_15(:),ilevmax_loc(:)
  type(amr_branch), pointer :: a
  double precision, allocatable :: pop(:,:)
  double precision :: velgrad,xav,yav,zav,turb
  integer :: ixx,iyy,izz,idum
  character*80 :: sispec,slevel
  !
  ! Action=0 means do nothing, action=1 means compute if not yet computed,
  ! action=2 means re-compute.
  !
  if(action.eq.0) then
     return
  elseif(action.eq.1) then
     if(allocated(lines_levelpop)) return
  endif
  !
  ! Check
  !
  if(lines_nrlevels_subset_max.le.0) then
     return
  endif
  !
  allocate(ilevmax_15(1:lines_nr_species),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: Could not allocate local ilevmax_15() array'
     stop
  endif
  !
  ! Remove any already existing array
  !
  if(allocated(lines_levelpop)) deallocate(lines_levelpop)
  !
  ! Create the level populations array
  !
  allocate(lines_levelpop(1:lines_nrlevels_subset_max,1:lines_nr_species,1:nrcells),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: Could not allocate the lines_levelpop() array'
     stop
  endif
  !
  ! Message
  !
  write(stdo,*) 'Computing level populations, and storing them in global array...'
  call flush(stdo)
  !
  ! Checks
  !
  if(lines_mode.eq.1) then 
     if(.not.allocated(lines_partition_temperature)) then
        write(stdo,*) 'ERROR: wanting to compute level populations '
        write(stdo,*) '       according to LTE prescription, but'
        write(stdo,*) '       partition function array not allocated.'
        stop 
     endif
  endif
  if(.not.allocated(gastemp)) then
     write(stdo,*) 'ERROR: Wanting to compute level populations '
     write(stdo,*) '       according to LTE prescription, but'
     write(stdo,*) '       gastemp array not allocated.'
     stop
  endif
  if(.not.allocated(gas_chemspec_numberdens)) then
     write(stdo,*) 'ERROR: Wanting to compute level populations '
     write(stdo,*) '       according to LTE prescription, but'
     write(stdo,*) '       gas_chemspec_numberdens array not allocated.'
     stop
  endif
  if(lines_mode.ge.3) then
     if(.not.allocated(collpartner_numberdens)) then
        write(stdo,*) 'ERROR: Wanting to compute non-LTE level populations but'
        write(stdo,*) '       collpartner_numberdens(:,:) array not allocated.'
        stop
     endif
     do ispec=1,lines_nr_species
        if(lines_species_fullmolec(ispec)) then
           if(lines_collisions_npartners(ispec).eq.0) then
              write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
              write(stdo,*) '        no collision rates are loaded for'
              write(stdo,*) '        this molecule, ispec=',ispec
              stop
           endif
           if(lines_collisions_npartners_used(ispec).eq.0) then
              write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
              write(stdo,*) '        no number densities of collision partners have been'
              write(stdo,*) '        specified for this molecule, ispec=',ispec
              stop
           endif
        endif
     enddo
  endif
  if((lines_mode.lt.1).or.(lines_mode.gt.4)) then
     write(stdo,*) 'ERROR: line_mode not known'
     stop
  endif
  !
  ! Reset counters and flags
  !
  lines_lvgesc_nriter   = 0.d0
  lines_lvgesc_nrsolves = 0.d0
  lines_maser_warning   = .false.
  ilevmax_15(:)         = 1
  !
  ! Parallel loop over all active cells (skip OpenMP for userdef mode 2 for safety)
  ! For lines_mode = 3 (LVG) and 4 (OptThin), batch 4 cells per thread into the
  ! AVX2 M-matrix solver with exact scalar fallback on any edge/non-converged cell.
  !
  if((lines_mode.eq.3).or.(lines_mode.eq.4)) then
     block
        integer :: icell0, k4, nb4, idx4(4), amask4, fb4, niter4(4), maser4(4), ip4, npart_u
        integer :: niter_cell
        logical :: has_len_b, has_turb_b, any_maser_b
        double precision :: gast4(4), nrdens4(4), velgrad4(4), lscale4(4), turb4(4)
        double precision, allocatable :: pop4(:,:,:), cnd4(:,:)
        has_len_b   = allocated(lines_escprob_lengthscale)
        has_turb_b  = allocated(lines_microturb)
        any_maser_b = .false.
        !$OMP PARALLEL DEFAULT(SHARED) &
        !$OMP& PRIVATE(icell0,k4,nb4,idx4,amask4,fb4,niter4,maser4,ip4,npart_u,niter_cell, &
        !$OMP& index,ispec,ilevsub,ilevel,gast4,nrdens4,velgrad4,lscale4,turb4,pop4,cnd4,ilevmax_loc,ierr) &
        !$OMP& REDUCTION(+:lines_lvgesc_nrsolves,lines_lvgesc_nriter) REDUCTION(.or.:any_maser_b)
        allocate(pop4(1:lines_maxnrlevels,1:4,1:lines_nr_species),STAT=ierr)
        if(ierr.ne.0) then
           write(stdo,*) 'ERROR: Could not allocate local pop4() array'
           stop
        endif
        allocate(cnd4(1:4,1:max(1,lines_collisions_npartmax)))
        allocate(ilevmax_loc(1:lines_nr_species))
        ilevmax_loc(:) = 1
        !$OMP DO SCHEDULE(DYNAMIC, 8)
        do icell0=1,nrcells,4
           nb4    = 0
           amask4 = 0
           idx4   = 0
           do k4=1,min(4, nrcells - icell0 + 1)
              if(amr_tree_present) then
                 index = cellindex(icell0 + k4 - 1)
              else
                 index = icell0 + k4 - 1
              endif
              if(index.gt.0) then
                 nb4 = nb4 + 1
                 idx4(nb4) = index
                 amask4 = ior(amask4, ishft(1, nb4 - 1))
              endif
           enddo
           if(nb4.eq.0) cycle
           do k4=1,nb4
              gast4(k4) = gastemp(idx4(k4))
              if(lines_mode.eq.3) then
                 call lines_compute_velgradient(idx4(k4), velgrad4(k4))
                 if(has_len_b) then
                    lscale4(k4) = lines_escprob_lengthscale(idx4(k4))
                    if(has_turb_b) then
                       turb4(k4) = lines_microturb(idx4(k4))
                    else
                       turb4(k4) = 0.d0
                    endif
                 else
                    lscale4(k4) = 0.d0
                    turb4(k4)   = 0.d0
                 endif
              else
                 velgrad4(k4) = 0.d0
                 lscale4(k4)  = 0.d0
                 turb4(k4)    = 0.d0
              endif
           enddo
           do k4=nb4+1,4
              gast4(k4) = gast4(1); velgrad4(k4) = velgrad4(1)
              lscale4(k4) = lscale4(1); turb4(k4) = turb4(1)
           enddo
           do ispec=1,lines_nr_species
              if(.not.lines_species_fullmolec(ispec)) cycle
              npart_u = lines_collisions_npartners_used(ispec)
              do k4=1,nb4
                 nrdens4(k4) = gas_chemspec_numberdens(ispec, idx4(k4))
              enddo
              do k4=nb4+1,4
                 nrdens4(k4) = nrdens4(1)
              enddo
              ! Pack global densities in the order of this molecule's rate tables.
              do ip4=1,npart_u
                 do k4=1,nb4
                    cnd4(k4,ip4) = collpartner_numberdens(lines_collisions_partners(ip4,ispec),idx4(k4))
                 enddo
                 do k4=nb4+1,4
                    cnd4(k4,ip4) = cnd4(1,ip4)
                 enddo
              enddo
              call lines_compute_nonlte_pop4(lines_mode, ispec, lines_nrlevels(ispec), &
                   lines_nrlines(ispec), npart_u, lines_collisions_npartmax,           &
                   amask4, has_len_b, gast4, nrdens4, velgrad4, lscale4, turb4, cnd4,  &
                   lines_maxnrlevels, pop4(1,1,ispec), niter4, maser4, fb4)
              do k4=1,nb4
                 if(iand(fb4, ishft(1, k4 - 1)).ne.0) then
                    if(lines_mode.eq.3) then
                       if(has_len_b) then
                          call lines_compute_lvgpop(ispec,lines_nrlevels(ispec),         &
                            lines_nrlines(ispec),npart_u,                                &
                            lines_collisions_nr_partner_names,gast4(k4),nrdens4(k4),     &
                            collpartner_numberdens(:,idx4(k4)),velgrad4(k4),             &
                            pop4(:,k4,ispec),lengthscale=lscale4(k4),                    &
                            turb=turb4(k4),niter_out=niter_cell)
                       else
                          call lines_compute_lvgpop(ispec,lines_nrlevels(ispec),         &
                            lines_nrlines(ispec),npart_u,                                &
                            lines_collisions_nr_partner_names,gast4(k4),nrdens4(k4),     &
                            collpartner_numberdens(:,idx4(k4)),velgrad4(k4),             &
                            pop4(:,k4,ispec),niter_out=niter_cell)
                       endif
                       lines_lvgesc_nrsolves = lines_lvgesc_nrsolves + 1.d0
                       lines_lvgesc_nriter   = lines_lvgesc_nriter + dble(niter_cell)
                    else
                       call lines_compute_optthinpop(ispec,lines_nrlevels(ispec),        &
                            lines_nrlines(ispec),npart_u,                                &
                            lines_collisions_nr_partner_names,gast4(k4),nrdens4(k4),     &
                            collpartner_numberdens(:,idx4(k4)),pop4(:,k4,ispec))
                    endif
                 elseif(lines_mode.eq.3) then
                    lines_lvgesc_nrsolves = lines_lvgesc_nrsolves + 1.d0
                    lines_lvgesc_nriter   = lines_lvgesc_nriter + dble(niter4(k4))
                    if(maser4(k4).ne.0) any_maser_b = .true.
                 endif
              enddo
           enddo
           do k4=1,nb4
              index = idx4(k4)
              do ispec=1,lines_nr_species
                 if(lines_species_fullmolec(ispec)) then
                    do ilevsub=1,lines_nrlevels_subset(ispec)
                       ilevel = lines_levels_subset(ilevsub,ispec)
                       lines_levelpop(ilevsub,ispec,index) = pop4(ilevel,k4,ispec)
                    enddo
                    do ilevel=lines_nrlevels(ispec),1,-1
                       if(pop4(ilevel,k4,ispec).gt.1d-15*gas_chemspec_numberdens(ispec,index)) exit
                    enddo
                    if(ilevel.gt.ilevmax_loc(ispec)) ilevmax_loc(ispec) = ilevel
                 endif
              enddo
           enddo
        enddo
        !$OMP END DO
        !$OMP CRITICAL(ilevmax_merge)
        do ispec=1,lines_nr_species
           if(ilevmax_loc(ispec).gt.ilevmax_15(ispec)) ilevmax_15(ispec) = ilevmax_loc(ispec)
        enddo
        !$OMP END CRITICAL(ilevmax_merge)
        deallocate(pop4,cnd4,ilevmax_loc)
        !$OMP END PARALLEL
        if(any_maser_b) lines_maser_warning = .true.
     end block
  else
  !$OMP PARALLEL IF(lines_mode.ne.2) DEFAULT(SHARED) &
  !$OMP& PRIVATE(icell,index,ispec,ilevsub,ilevel,velgrad,xav,yav,zav,turb, &
  !$OMP& ixx,iyy,izz,a,pop,ilevmax_loc,ierr) &
  !$OMP& REDUCTION(+:lines_lvgesc_nrsolves,lines_lvgesc_nriter)
  allocate(pop(1:lines_maxnrlevels,1:lines_nr_species),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: Could not allocate local pop() array'
     stop
  endif
  allocate(ilevmax_loc(1:lines_nr_species))
  ilevmax_loc(:) = 1
  !$OMP DO SCHEDULE(DYNAMIC, 32)
  do icell=1,nrcells
     if(amr_tree_present) then
        index = cellindex(icell)
     else
        index = icell
     endif
     if(index.le.0) cycle
     !
     ! Compute the local level populations
     !
     if(lines_mode.eq.1) then
        do ispec=1,lines_nr_species
           if(lines_species_fullmolec(ispec)) then
              call lines_compute_ltepop(ispec,             &
                   lines_nrlevels(ispec),gastemp(index),   &
                   gas_chemspec_numberdens(ispec,index),   &
                   pop(:,ispec))
           endif
        enddo
     elseif(lines_mode.eq.2) then
        if(amr_tree_present) then
           a => amr_index_to_leaf(index)%link
           xav = amr_finegrid_xc(a%ixyzf(1),1,a%level)
           yav = amr_finegrid_xc(a%ixyzf(2),2,a%level)
           zav = amr_finegrid_xc(a%ixyzf(3),3,a%level)
        else
           call amr_regular_get_ixyz(index,ixx,iyy,izz)
           xav = amr_finegrid_xc(ixx,1,0)
           yav = amr_finegrid_xc(iyy,2,0)
           zav = amr_finegrid_xc(izz,3,0)
        endif
        do ispec=1,lines_nr_species
           if(lines_species_fullmolec(ispec)) then
              call userdef_compute_levelpop(ispec,            &
                   lines_nrlevels(ispec),index,               &
                   xav,yav,zav,                               &
                   gas_chemspec_numberdens(ispec,index),      &
                   pop(:,ispec))
           endif
        enddo
     endif
     !
     ! Store populations in global array
     !
     do ispec=1,lines_nr_species
        if(lines_species_fullmolec(ispec)) then
           do ilevsub=1,lines_nrlevels_subset(ispec)
              ilevel = lines_levels_subset(ilevsub,ispec)
              lines_levelpop(ilevsub,ispec,index) = pop(ilevel,ispec)
           enddo
        endif
     enddo
     !
     ! Track max level populated above 1d-15
     !
     do ispec=1,lines_nr_species
        if(lines_species_fullmolec(ispec)) then
           do ilevel=lines_nrlevels(ispec),1,-1
              if(pop(ilevel,ispec).gt.1d-15*gas_chemspec_numberdens(ispec,index)) exit
           enddo
           if(ilevel.gt.ilevmax_loc(ispec)) then
              ilevmax_loc(ispec) = ilevel
           endif
        endif
     enddo
  enddo
  !$OMP END DO
  !$OMP CRITICAL(ilevmax_merge)
  do ispec=1,lines_nr_species
     if(ilevmax_loc(ispec).gt.ilevmax_15(ispec)) ilevmax_15(ispec) = ilevmax_loc(ispec)
  enddo
  !$OMP END CRITICAL(ilevmax_merge)
  deallocate(pop,ilevmax_loc)
  !$OMP END PARALLEL
  endif
  !
  ! Message about the nr of iterations
  !
  if(lines_lvgesc_nrsolves.gt.0.d0) then
     lines_lvgesc_nriter = lines_lvgesc_nriter / lines_lvgesc_nrsolves
     write(stdo,*) '---> Average nr of iterations in the LVG/escape-probability solver: ',lines_lvgesc_nriter
  endif
  !
  ! If masers are detected, then make a message
  !
  if(lines_maser_warning) then
     write(stdo,*) 'WARNING: Masering (negative opacity) was detected in the line transfer.'
     write(stdo,*) '         In those cases the opacity was set to 0 in the non-LTE iteration.'
  endif
  !
  ! Message about nr of levels that are non-zero populated
  !
  if(lines_mode.gt.1) then
     do ispec=1,lines_nr_species
        if(lines_species_fullmolec(ispec)) then
           if(ilevmax_15(ispec).lt.lines_nrlevels(ispec)) then
              call integer_to_string(ispec,sispec)
              idum = ilevmax_15(ispec)
              call integer_to_string(idum,slevel)
              write(stdo,*) '---> For molecule/atom '//trim(sispec)//' only levels up to ilevel='//trim(slevel)// &
                   ' are populated above 1E-15 (fractional population).' 
              idum = lines_nrlevels(ispec)-ilevmax_15(ispec)
              call integer_to_string(idum,slevel)
              write(stdo,*) '     This means that the top '//trim(slevel)//' levels are as good as empty everywhere.'
              write(stdo,*) '     This is not a problem, but if the code is slow, maybe it is because'
              write(stdo,*) '     it wastes time doing matrix LU-decomposition for more levels than necessary.'
              write(stdo,*) '     By trimming these top levels from the molecular/atomic data file you could'
              write(stdo,*) '     speed up the code. But beware: if you later have a hotter setup and still'
              write(stdo,*) '     use the trimmed molecular data file, you might get wrong results. So this'
              write(stdo,*) '     speed-up advice is at your own risk!'
           endif
        endif
     enddo
  endif
  !
  deallocate(ilevmax_15)
  !
end subroutine lines_compute_and_store_local_populations

!-------------------------------------------------------------------------
!                      GET SRC AND ALP LOCALLY 
!-------------------------------------------------------------------------
subroutine sources_get_src_alp(inu0,inu1,nf,src,alp,inclstokes,skip_lines)
  implicit none
  !GCC$ builtin (exp) attributes simd (notinbranch) if('x86_64')
  integer :: ispec,inu,itemplate,inu0,inu1,nf,ilevel,ilevsub,k,nf_loc
  double precision :: dum,dummy,src(nf,1:4),alp(nf)
  double precision :: xav,yav,zav
  double precision :: rlen,cosp,sinp,cost,sint,vx,vy,vz
  double precision :: velgrad,turb
  double precision :: phievent
  double precision :: dd,dt,prev_dt,invT,xx,bpl,invalp,sd
  double precision :: bpl_buf(1:4096)
  double precision, parameter :: explargest = 709.78271d0
  integer :: iphievent
  logical :: inclstokes,do_lines,have_bpl,use_bpl_buf
  logical, optional, intent(in) :: skip_lines
  !
  do_lines = rt_incl_lines
  if(present(skip_lines)) then
     if(skip_lines) do_lines = .false.
  endif
  !
  ! Fast path if outside the grid (ray_index <= 0)
  !
  if(ray_index.le.0) then
     alp(inu0:inu1) = 0.d0
     if(inclstokes) then
        src(inu0:inu1,1:4) = 0.d0
     else
        src(inu0:inu1,1) = 0.d0
     endif
     return
  endif
  !
  ! Fast partial-cache path for 2D axisymmetric scattering (cached alp + thermal j_nu)
  !
  if(sources_cache_2daniso .and. (inu0.eq.sources_cache_inu0) .and. (inu1.eq.sources_cache_inu1)) then
     nf_loc = inu1 - inu0 + 1
     xav = 0.5d0 * ( ray_cart_x + ray_prev_x )
     yav = 0.5d0 * ( ray_cart_y + ray_prev_y )
     if((xav.eq.0.d0).and.(yav.eq.0.d0)) then
        phievent = pi + pihalf
     else
        phievent = atan2(yav, xav)
        if(phievent.lt.0.d0) phievent = phievent + twopi
     endif
     iphievent = floor(dust_2daniso_nphi*phievent/twopi) + 1
     if(iphievent.lt.1) iphievent = 1
     if(iphievent.gt.dust_2daniso_nphi) iphievent = dust_2daniso_nphi
     if(inclstokes) then
        if(camera_mcscat_monochromatic) then
           do k=1,nf_loc
              inu = inu0 + k - 1
              alp(inu) = sources_cache_alp(k,ray_index)
              invalp   = 1.d0 / (alp(inu) + 1.d-199)
              src(inu,1) = (sources_cache_src(k,1,ray_index) + &
                   0.5d0*(mcscat_scatsrc_iquv(1,ray_index,1,iphievent) + mcscat_scatsrc_iquv(1,ray_index,1,iphievent+1))) * invalp
              src(inu,2) = (0.5d0*(mcscat_scatsrc_iquv(1,ray_index,2,iphievent) + mcscat_scatsrc_iquv(1,ray_index,2,iphievent+1))) * invalp
              src(inu,3) = (0.5d0*(mcscat_scatsrc_iquv(1,ray_index,3,iphievent) + mcscat_scatsrc_iquv(1,ray_index,3,iphievent+1))) * invalp
              src(inu,4) = (0.5d0*(mcscat_scatsrc_iquv(1,ray_index,4,iphievent) + mcscat_scatsrc_iquv(1,ray_index,4,iphievent+1))) * invalp
           enddo
        else
           do k=1,nf_loc
              inu = inu0 + k - 1
              alp(inu) = sources_cache_alp(k,ray_index)
              invalp   = 1.d0 / (alp(inu) + 1.d-199)
              src(inu,1) = (sources_cache_src(k,1,ray_index) + &
                   0.5d0*(mcscat_scatsrc_iquv(inu,ray_index,1,iphievent) + mcscat_scatsrc_iquv(inu,ray_index,1,iphievent+1))) * invalp
              src(inu,2) = (0.5d0*(mcscat_scatsrc_iquv(inu,ray_index,2,iphievent) + mcscat_scatsrc_iquv(inu,ray_index,2,iphievent+1))) * invalp
              src(inu,3) = (0.5d0*(mcscat_scatsrc_iquv(inu,ray_index,3,iphievent) + mcscat_scatsrc_iquv(inu,ray_index,3,iphievent+1))) * invalp
              src(inu,4) = (0.5d0*(mcscat_scatsrc_iquv(inu,ray_index,4,iphievent) + mcscat_scatsrc_iquv(inu,ray_index,4,iphievent+1))) * invalp
           enddo
        endif
     else
        if(camera_mcscat_monochromatic) then
           do k=1,nf_loc
              inu = inu0 + k - 1
              alp(inu) = sources_cache_alp(k,ray_index)
              src(inu,1) = (sources_cache_src(k,1,ray_index) + &
                   0.5d0*(mcscat_scatsrc_iquv(1,ray_index,1,iphievent) + mcscat_scatsrc_iquv(1,ray_index,1,iphievent+1))) / &
                   (alp(inu) + 1.d-199)
           enddo
        else
           do k=1,nf_loc
              inu = inu0 + k - 1
              alp(inu) = sources_cache_alp(k,ray_index)
              src(inu,1) = (sources_cache_src(k,1,ray_index) + &
                   0.5d0*(mcscat_scatsrc_iquv(inu,ray_index,1,iphievent) + mcscat_scatsrc_iquv(inu,ray_index,1,iphievent+1))) / &
                   (alp(inu) + 1.d-199)
           enddo
        endif
     endif
     return
  endif
  !
  ! Find the local line-related quantities
  !
  if(do_lines) then
        if(debug_check_all.eq.1) then
           if(.not.allocated(lines_ray_levpop)) stop 3023
           if(.not.allocated(gas_chemspec_numberdens)) stop 3024
           if((lines_mode.gt.0).and.(lines_nrlevels_subset_max.gt.0).and..not.allocated(lines_levelpop)) stop 3025
        endif
        !
        ! Compute the local level populations
        !
        if(lines_mode.gt.0) then
           !
           ! Get the level populations from the big stored array,
           ! meaning that they (should) have been calculated beforehand.
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then           
                 if(debug_check_all.eq.1) then
                    lines_ray_levpop(:,ispec,1) = 1d90
                 endif
                 !
                 ! Now copy the levels from the big array to the local array
                 !
                 do ilevsub=1,lines_nrlevels_subset(ispec)
                    ilevel = lines_levels_subset(ilevsub,ispec)
                    lines_ray_levpop(ilevel,ispec,1) =            &
                         lines_levelpop(ilevsub,ispec,ray_index)
                 enddo
              endif
           enddo
           !
        elseif(lines_mode.eq.-1) then
           !
           ! On-the-fly LTE population calculation
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 call lines_compute_ltepop_subset(lines_nrlevels(ispec),    &
                      active_nrlevels(ispec),                               &
                      active_levels(:,ispec),                               &
                      ispec,gastemp(ray_index),                             &
                      gas_chemspec_numberdens(ispec,ray_index),             &
                      lines_ray_levpop(:,ispec,1))
              endif
           enddo
        elseif(lines_mode.eq.-2) then
           !
           ! On-the-fly user-defined populations
           ! 
           ! First find the "average" position along this ray segment
           !
           xav = 0.5d0 * ( ray_cart_x + ray_prev_x )
           yav = 0.5d0 * ( ray_cart_y + ray_prev_y )
           zav = 0.5d0 * ( ray_cart_z + ray_prev_z )
           !
           ! On-the-fly user-defined population calculation
           !
           do ispec=1,lines_nr_species
              if(lines_species_fullmolec(ispec)) then
                 call userdef_compute_levelpop(ispec,                &
                      lines_nrlevels(ispec),ray_index,               &
                      xav,yav,zav,                                   &
                      gas_chemspec_numberdens(ispec,ray_index),      &
                      lines_ray_levpop(:,ispec,1))
              endif
           enddo
        elseif((lines_mode.eq.-3).or.(lines_mode.eq.-4)) then
           !
           ! On-the-fly LVG (-3) / OptThin (-4) populations with tiny 256-slot
           ! thread-local direct-mapped cache (~60 KB/thread) so neighboring
           ! camera pixels reuse exact cell populations without global RAM bloat.
           !
           block
              integer :: otf_slot
              logical :: otf_hit
              if((otf_gen_loc.ne.sources_otf_cache_gen).or.(otf_mode_loc.ne.lines_mode).or. &
                 (.not.allocated(otf_cell_loc))) then
                 if(.not.allocated(otf_cell_loc)) allocate(otf_cell_loc(1:OTF_CACHE_SLOTS))
                 if(allocated(otf_pop_loc)) then
                    if((size(otf_pop_loc,1).ne.lines_maxnrlevels).or. &
                       (size(otf_pop_loc,2).ne.lines_nr_species)) deallocate(otf_pop_loc)
                 endif
                 if(.not.allocated(otf_pop_loc)) then
                    allocate(otf_pop_loc(1:lines_maxnrlevels,1:lines_nr_species,1:OTF_CACHE_SLOTS))
                 endif
                 otf_cell_loc(:) = -1
                 otf_gen_loc     = sources_otf_cache_gen
                 otf_mode_loc    = lines_mode
              endif
              otf_slot = iand(int(ishft(int(ray_index, 8) * 2654435761_8, -21)), OTF_CACHE_SLOTS - 1) + 1
              otf_hit  = (otf_cell_loc(otf_slot).eq.ray_index)
              if(otf_hit) then
                 do ispec=1,lines_nr_species
                    if(lines_species_fullmolec(ispec)) then
                       lines_ray_levpop(1:lines_nrlevels(ispec),ispec,1) = &
                            otf_pop_loc(1:lines_nrlevels(ispec),ispec,otf_slot)
                    endif
                 enddo
              else
                 if(lines_mode.eq.-3) then
                    call lines_compute_velgradient(ray_index,velgrad)
                    do ispec=1,lines_nr_species
                       if(lines_species_fullmolec(ispec)) then
                          if(lines_collisions_npartners(ispec).eq.0) then
                             write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                             write(stdo,*) '        no collision rates are loaded for'
                             write(stdo,*) '        this molecule, ispec=',ispec
                             stop
                          endif
                          if(lines_collisions_npartners_used(ispec).eq.0) then
                             write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                             write(stdo,*) '        no number densities of collision partners have been'
                             write(stdo,*) '        specified for this molecule, ispec=',ispec
                             stop
                          endif
                          if(allocated(lines_escprob_lengthscale)) then
                             if(allocated(lines_microturb)) then
                                turb = lines_microturb(ray_index)
                             else
                                turb = 0.d0
                             endif
                             call lines_compute_lvgpop(ispec,lines_nrlevels(ispec),         &
                               lines_nrlines(ispec),lines_collisions_npartners_used(ispec), &
                               lines_collisions_nr_partner_names,gastemp(ray_index),        &
                               gas_chemspec_numberdens(ispec,ray_index),                    &
                               collpartner_numberdens(:,ray_index),                         &
                               velgrad,lines_ray_levpop(:,ispec,1),                         &
                               lengthscale=lines_escprob_lengthscale(ray_index),            &
                               turb=turb)
                          else
                             call lines_compute_lvgpop(ispec,lines_nrlevels(ispec),         &
                               lines_nrlines(ispec),lines_collisions_npartners_used(ispec), &
                               lines_collisions_nr_partner_names,gastemp(ray_index),        &
                               gas_chemspec_numberdens(ispec,ray_index),                    &
                               collpartner_numberdens(:,ray_index),                         &
                               velgrad,lines_ray_levpop(:,ispec,1))
                          endif
                          otf_pop_loc(1:lines_nrlevels(ispec),ispec,otf_slot) = &
                               lines_ray_levpop(1:lines_nrlevels(ispec),ispec,1)
                       endif
                    enddo
                 else
                    do ispec=1,lines_nr_species
                       if(lines_species_fullmolec(ispec)) then
                          if(lines_collisions_npartners(ispec).eq.0) then
                             write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                             write(stdo,*) '        no collision rates are loaded for'
                             write(stdo,*) '        this molecule, ispec=',ispec
                             stop
                          endif
                          if(lines_collisions_npartners_used(ispec).eq.0) then
                             write(stdo,*) 'ERROR in line transfer: Cannot do non-LTE transfer because'
                             write(stdo,*) '        no number densities of collision partners have been'
                             write(stdo,*) '        specified for this molecule, ispec=',ispec
                             stop
                          endif
                          call lines_compute_optthinpop(ispec,lines_nrlevels(ispec),        &
                               lines_nrlines(ispec),lines_collisions_npartners_used(ispec), &
                               lines_collisions_nr_partner_names,gastemp(ray_index),        &
                               gas_chemspec_numberdens(ispec,ray_index),                    &
                               collpartner_numberdens(:,ray_index),                         &
                               lines_ray_levpop(:,ispec,1))
                          otf_pop_loc(1:lines_nrlevels(ispec),ispec,otf_slot) = &
                               lines_ray_levpop(1:lines_nrlevels(ispec),ispec,1)
                       endif
                    enddo
                 endif
                 otf_cell_loc(otf_slot) = ray_index
              endif
           end block
        elseif(lines_mode.eq.-10) then
           !
           ! Entirely general userdef routine for computation of level populations
           ! NOTE: This mode is only available as on-the-fly calculation.
           !
           call userdef_general_compute_levelpop(ray_index, lines_ray_levpop(:,:,1))
        else
           write(stdo,*) 'ERROR: line_mode not known'
           stop
        endif
        !
        ! Copy the temperature and turbulence to local variable
        !
        lines_ray_temp(1)       = gastemp(ray_index)
        if(allocated(lines_microturb)) then
           lines_ray_turb(1)    = lines_microturb(ray_index)
        else
           lines_ray_turb(1)    = 1.d-30
        endif
        !
        ! If linelist molecules are present, then we must also store the
        ! number densities of the molecules
        !
        if(allocated(lines_linelist_eup)) then
           do ispec=1,lines_nr_species
              lines_ray_nrdens(ispec,1) = gas_chemspec_numberdens(ispec,ray_index)
           enddo
        endif
        !
        ! Compute the Lorentz delta parameter in case we are using the Voigt profile
        ! (Added by Thomas Peters 2011)
        !
        if(lines_profile.eq.1) call userdef_compute_lorentz_delta(ray_index)
        !
        ! Compute the doppler shift
        !
        ! ********** CHECK THE SIGN! ***********
        !
        if(igrid_coord.lt.100) then
           !
           ! Cartesian coordinates:
           !
           dummy = gasvelocity(1,ray_index) * ray_cart_dirx +   &
                   gasvelocity(2,ray_index) * ray_cart_diry +   &
                   gasvelocity(3,ray_index) * ray_cart_dirz
        elseif(igrid_coord.lt.200) then
           !
           ! Spherical coordinates: Here component 1 is the v_r component,
           ! component 2 is the v_theta component (in the same unit as
           ! v_r, i.e. cm/s) and component 3 is the v_phi component (also
           ! in the same unit: cm/s).
           !
           xav   = 0.5d0 * ( ray_cart_x + ray_prev_x )
           yav   = 0.5d0 * ( ray_cart_y + ray_prev_y )
           zav   = 0.5d0 * ( ray_cart_z + ray_prev_z )
           dummy = xav**2+yav**2
           rlen  = sqrt(dummy+zav**2)+1d-90
           dummy = sqrt(dummy)+1d-90
           cosp  = xav/dummy
           sinp  = yav/dummy
           cost  = zav/rlen
           sint  = dummy/rlen
           dummy = sint * gasvelocity(1,ray_index) +   &
                   cost * gasvelocity(2,ray_index) 
           vx    = cosp * dummy - sinp * gasvelocity(3,ray_index)
           vy    = sinp * dummy + cosp * gasvelocity(3,ray_index)
           vz    = cost * gasvelocity(1,ray_index) -   &
                   sint * gasvelocity(2,ray_index)
           dummy = vx * ray_cart_dirx +   &
                   vy * ray_cart_diry +   &
                   vz * ray_cart_dirz
        else
           stop 501
        endif
        lines_ray_doppler(1) = dummy / cc
  endif
  !
  ! Compute the source terms and extinction coefficients
  !
  ! ...Reset the alp and src
  !
  alp(inu0:inu1) = 0.d0
  if(inclstokes) then
     src(inu0:inu1,1:4) = 0.d0
  else
     src(inu0:inu1,1) = 0.d0
  endif
  !
  ! ...Add the dust emission and extinction (thread-safe, loop-inverted, inline Planck)
  !
  if(rt_incl_dust) then
     nf_loc = inu1 - inu0 + 1
     if(alignment_mode.eq.0) then
        use_bpl_buf = (dust_nr_species.gt.1).and.(nf_loc.le.4096)
        have_bpl    = .false.
        prev_dt     = -1.d0
        do ispec=1,dust_nr_species
           dd = dustdens(ispec,ray_index)
           if(dd.le.0.d0) cycle
           do inu=inu0,inu1
              alp(inu) = alp(inu) + dd * sources_dustkappa_tot(inu,ispec)
           enddo
           dt = dusttemp(ispec,ray_index)
           if(dt.gt.0.d0) then
              if(use_bpl_buf) then
                 if((.not.have_bpl).or.(dt.ne.prev_dt)) then
                    invT = 1.d0 / dt
                    !$OMP SIMD PRIVATE(k,inu,xx)
                    do k=1,nf_loc
                       inu = inu0 + k - 1
                       xx  = sources_hnu_over_k(inu) * invT
                       bpl_buf(k) = merge(0.d0, &
                            sources_bplanck_pref(inu) / (exp(min(xx, explargest)) - 1.d0) + 1.d-290, &
                            xx.gt.explargest)
                    enddo
                    prev_dt  = dt
                    have_bpl = .true.
                 endif
                 do k=1,nf_loc
                    inu = inu0 + k - 1
                    src(inu,1) = src(inu,1) + (dd * sources_dustkappa_a(inu,ispec)) * bpl_buf(k)
                 enddo
              else
                 invT = 1.d0 / dt
                 !$OMP SIMD PRIVATE(inu,xx,bpl)
                 do inu=inu0,inu1
                    xx  = sources_hnu_over_k(inu) * invT
                    bpl = merge(0.d0, &
                         sources_bplanck_pref(inu) / (exp(min(xx, explargest)) - 1.d0) + 1.d-290, &
                         xx.gt.explargest)
                    src(inu,1) = src(inu,1) + (dd * sources_dustkappa_a(inu,ispec)) * bpl
                 enddo
              endif
           endif
        enddo
     else
        !
        ! For alignment mode: only do scattering part of angle-averaged opacity
        !
        do ispec=1,dust_nr_species
           dd = dustdens(ispec,ray_index)
           if(dd.le.0.d0) cycle
           do inu=inu0,inu1
              alp(inu) = alp(inu) + dd * sources_dustkappa_s(inu,ispec)
           enddo
        enddo
     endif
     !
     ! Then the scattering part; this part also should be done for aligned grains
     !
     if(scattering_mode.ge.1) then
        if(.not.dust_2daniso) then
           if(inclstokes) then
              if(camera_mcscat_monochromatic) then
                 do inu=inu0,inu1
                    src(inu,1:4) = src(inu,1:4) + mcscat_scatsrc_iquv(1,ray_index,1:4,mcscat_current_dir)
                 enddo
              else
                 do inu=inu0,inu1
                    src(inu,1:4) = src(inu,1:4) + mcscat_scatsrc_iquv(inu,ray_index,1:4,mcscat_current_dir)
                 enddo
              endif
           else
              if(camera_mcscat_monochromatic) then
                 do inu=inu0,inu1
                    src(inu,1) = src(inu,1) + mcscat_scatsrc_iquv(1,ray_index,1,mcscat_current_dir)
                 enddo
              else
                 do inu=inu0,inu1
                    src(inu,1) = src(inu,1) + mcscat_scatsrc_iquv(inu,ray_index,1,mcscat_current_dir)
                 enddo
              endif
           endif
        else
           !
           ! Special 2-D axisymmetric mode: compute azimuth index ONCE outside frequency loop
           !
           xav = 0.5d0 * ( ray_cart_x + ray_prev_x )
           yav = 0.5d0 * ( ray_cart_y + ray_prev_y )
           if((xav.eq.0.d0).and.(yav.eq.0.d0)) then
              phievent = pi + pihalf
           else
              phievent = atan2(yav, xav)
              if(phievent.lt.0.d0) phievent = phievent + twopi
           endif
           iphievent = floor(dust_2daniso_nphi*phievent/twopi) + 1
           if(iphievent.lt.1) iphievent = 1
           if(iphievent.gt.dust_2daniso_nphi) iphievent = dust_2daniso_nphi
           if(inclstokes) then
              if(camera_mcscat_monochromatic) then
                 do inu=inu0,inu1
                    src(inu,1:4) = src(inu,1:4) + 0.5d0 * (mcscat_scatsrc_iquv(1,ray_index,1:4,iphievent) + &
                                                           mcscat_scatsrc_iquv(1,ray_index,1:4,iphievent+1))
                 enddo
              else
                 do inu=inu0,inu1
                    src(inu,1:4) = src(inu,1:4) + 0.5d0 * (mcscat_scatsrc_iquv(inu,ray_index,1:4,iphievent) + &
                                                           mcscat_scatsrc_iquv(inu,ray_index,1:4,iphievent+1))
                 enddo
              endif
           else
              if(camera_mcscat_monochromatic) then
                 do inu=inu0,inu1
                    src(inu,1) = src(inu,1) + 0.5d0 * (mcscat_scatsrc_iquv(1,ray_index,1,iphievent) + &
                                                       mcscat_scatsrc_iquv(1,ray_index,1,iphievent+1))
                 enddo
              else
                 do inu=inu0,inu1
                    src(inu,1) = src(inu,1) + 0.5d0 * (mcscat_scatsrc_iquv(inu,ray_index,1,iphievent) + &
                                                       mcscat_scatsrc_iquv(inu,ray_index,1,iphievent+1))
                 enddo
              endif
           endif
        endif
     endif
  endif
  !
  ! ...Then the continuous stellar source part
  !
  if(incl_stellarsrc.ne.0) then
     do itemplate=1,stellarsrc_nrtemplates
        sd = stellarsrc_dens(itemplate,ray_index)
        if(sd.eq.0.d0) cycle
        do inu=inu0,inu1
           src(inu,1) = src(inu,1) + sd * sources_stellarsrc_templates(inu,itemplate)
        enddo
     enddo
  endif
  !
  ! ...Add gas continuum sources, if applicable
  !
  if(rt_incl_gascont) then
     call gascont_addto_jnu_alpnu(ray_index,sources_nrfreq,inu0,inu1,   &
          sources_frequencies(:),src(:,1),alp(:))
  endif
  !
  ! ...Add the line sources and extinction, unless doppler catching or skipped
  !
  if(do_lines.and.(.not.sources_catch_doppler_line)) then
     call lines_serial_addto_jnu_alpnu(sources_nrfreq,inu0,inu1,   &
          sources_frequencies(:),src(:,1),alp(:))
  endif
  !
  ! ...Add the user-defined emissivity and absorptivity
  !
  if(rt_incl_userdef_srcalp) then
     call userdef_srcalp(ray_index,sources_nrfreq,inu0,inu1,     &
                         sources_frequencies(:),src(:,:),alp(:))
  endif
  !
  ! Now divide by the total opacity to obtain the source function
  !
  if(inclstokes) then
     do inu=inu0,inu1
        invalp = 1.d0 / ( alp(inu) + 1d-199 )
        src(inu,1) = src(inu,1) * invalp
        src(inu,2) = src(inu,2) * invalp
        src(inu,3) = src(inu,3) * invalp
        src(inu,4) = src(inu,4) * invalp
     enddo
  else
     do inu=inu0,inu1
        src(inu,1) = src(inu,1) / ( alp(inu) + 1d-199 )
     enddo
  endif
  !
end subroutine sources_get_src_alp


!==========================================================================
!        SUBROUTINES FOR SECOND ORDER INTEGRATION ON VERTEX GRID
!==========================================================================

!--------------------------------------------------------------------------
!            COMPUTE SOURCE FUNCTION AND ALPHA AT VERTICES
!
! This subroutine is used for the second-order integration of the transfer
! equation. For this we need to know the sources at the corner points.
!
! NOTE: If sources_interpol_jnu is set, then snu = jnu rather than the
!       source function jnu/anu. 
!
! NOTE: Before calling this subroutine, please set the ray_cart_dirx,y,z
!       to the correct values: the direction in which the rays toward the
!       observer point. If you use local observer mode, then you must
!       let the sources_module know by setting sources_localobserver=.true.
!       and setting sources_observer_position(:) to the position of the
!       observer.
!--------------------------------------------------------------------------
subroutine sources_compute_snualphanu_at_vertices(inu,inclstokes)
  implicit none
  integer :: inu,icell,ivt,ix,iy,iz,cnt,icnt,ispec,il,max_act
  integer :: ixx,iyy,izz,idx_c,ix_c,iy_c,iz_c
  double precision :: nu,snu(1:4),anu,dpl,trb,tmp,lor,inv_cnt
  double precision :: r,theta,phi
  double precision :: dirx,diry,dirz
  double precision, allocatable :: src(:,:),alp(:)
  double precision, allocatable :: nup(:),ndown(:)
  type(amr_branch), pointer :: b
  logical :: inclstokes,dc_compute,dc_reuse
  !
  ! Check if frequency index is in range
  !
  if(inu.gt.sources_nrfreq) then
     write(stdo,*) 'ERROR when computing snu and alphanu at vertices:'
     write(stdo,*) '      inu out of range.'
     stop
  endif
  if(sources_localobserver) then
     write(stdo,*) 'Local observer for now not possible in second order integration'
     stop
  endif
  !
  ! Capture master thread viewing direction for all OpenMP worker threads
  !
  dirx = ray_cart_dirx
  diry = ray_cart_diry
  dirz = ray_cart_dirz
  nu   = sources_frequencies(inu)
  !
  ! Check if Doppler-catching vertex arrays can be reused from previous channel
  !
  dc_reuse = .false.
  if(sources_catch_doppler_line) then
     if(sources_vertex_dc_matches_active()) then
        if((abs(sources_vert_dc_dir(1)-dirx) + abs(sources_vert_dc_dir(2)-diry) + &
            abs(sources_vert_dc_dir(3)-dirz)).lt.1d-14) then
           dc_reuse = .true.
        endif
     endif
  endif
  dc_compute = sources_catch_doppler_line .and. (.not.dc_reuse)
  !
  ! Fill the cell center values of j_nu and alpha_nu in parallel
  !
  !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(icell,b,ixx,iyy,izz,r,theta,phi,icnt,src,alp,nup,ndown)
  ray_cart_dirx = dirx
  ray_cart_diry = diry
  ray_cart_dirz = dirz
  allocate(src(1:sources_nrfreq,1:4))
  allocate(alp(1:sources_nrfreq))
  if(dc_compute) then
     allocate(nup(1:sources_vertex_lines_nractivetot))
     allocate(ndown(1:sources_vertex_lines_nractivetot))
  endif
  !$OMP DO SCHEDULE(DYNAMIC, 64)
  do icell=1,nrcells
     if(amr_tree_present) then
        ray_index = cellindex(icell)
        b => amr_index_to_leaf(ray_index)%link
        if(.not.associated(b)) stop 3130
        ray_cart_x = amr_finegrid_xc(b%ixyzf(1),1,b%level)
        ray_cart_y = amr_finegrid_xc(b%ixyzf(2),2,b%level)
        ray_cart_z = amr_finegrid_xc(b%ixyzf(3),3,b%level)
     else
        ray_index = icell
        call amr_regular_get_ixyz(ray_index,ixx,iyy,izz)
        ray_cart_x = amr_finegrid_xc(ixx,1,0)
        ray_cart_y = amr_finegrid_xc(iyy,2,0)
        ray_cart_z = amr_finegrid_xc(izz,3,0)
     endif
     !
     ! If spherical coordinates, then convert to cartesian
     ! BUGFIX: 06.03.2015-2
     !
     if((igrid_coord.ge.100).and.(igrid_coord.lt.200)) then
        r          = ray_cart_x
        theta      = ray_cart_y
        phi        = ray_cart_z
        ray_cart_x = r*sin(theta)*cos(phi)
        ray_cart_y = r*sin(theta)*sin(phi)
        ray_cart_z = r*cos(theta)
     endif
     ray_prev_x = ray_cart_x
     ray_prev_y = ray_cart_y
     ray_prev_z = ray_cart_z
     !
     call sources_get_src_alp(inu,inu,sources_nrfreq,src,alp,inclstokes,skip_lines=dc_reuse)
     !
     sources_cell_anu(ray_index) = alp(inu)
     if(inclstokes) then
        if(sources_interpol_jnu) then
           sources_cell_snu(ray_index,1:4) = src(inu,1:4)*alp(inu)
        else
           sources_cell_snu(ray_index,1:4) = src(inu,1:4)
        endif
     else
        if(sources_interpol_jnu) then
           sources_cell_snu(ray_index,1) = src(inu,1)*alp(inu)
        else
           sources_cell_snu(ray_index,1) = src(inu,1)
        endif
     endif
     !
     if(dc_compute) then
        sources_cell_doppler(ray_index) = lines_ray_doppler(1)
        if(lines_profile.eq.1) sources_cell_lorentz(ray_index) = lines_ray_lorentz_delta(1)
        call lines_get_active_nup_ndown(sources_vertex_lines_nractivetot,nup,ndown)
        do icnt=1,sources_vertex_lines_nractivetot
           sources_cell_line_nup(icnt,ray_index)   = nup(icnt)
           sources_cell_line_ndown(icnt,ray_index) = ndown(icnt)
        enddo
     endif
  enddo
  !$OMP END DO
  deallocate(src,alp)
  if(allocated(nup)) deallocate(nup,ndown)
  !$OMP END PARALLEL
  !
  ! Now average these onto the corner vertices in parallel
  !
  !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(ivt,snu,anu,cnt,dpl,trb,tmp,lor,inv_cnt, &
  !$OMP& ixx,iyy,izz,ix,iy,iz,idx_c,ix_c,iy_c,iz_c,icnt,nup,ndown)
  if(dc_compute) then
     allocate(nup(1:sources_vertex_lines_nractivetot))
     allocate(ndown(1:sources_vertex_lines_nractivetot))
  endif
  !$OMP DO SCHEDULE(GUIDED)
  do ivt=1,amr_nr_vertices
     snu(1:4)=0.d0
     anu=0.d0
     cnt=0
     if(dc_compute) then
        dpl        = 0.d0
        trb        = 0.d0
        tmp        = 0.d0
        lor        = 0.d0
        nup(:)     = 0.d0
        ndown(:)   = 0.d0
     endif
     if(.not.amr_tree_present) then
        call amr_regular_get_vertex_ixyz(ivt,ixx,iyy,izz)
     endif
     do iz=1,1+amr_zdim
        do iy=1,1+amr_ydim
           do ix=1,1+amr_xdim
              if(amr_tree_present) then
                 if(associated(amr_vertex_cells(ix,iy,iz,ivt)%link)) then
                    idx_c = amr_vertex_cells(ix,iy,iz,ivt)%link%leafindex
                 else
                    idx_c = 0
                 endif
              else
                 if(amr_xdim.eq.1) then
                    ix_c = ixx+ix-2
                 else
                    ix_c = 1
                 endif
                 if(amr_ydim.eq.1) then
                    iy_c = iyy+iy-2
                 else
                    iy_c = 1
                 endif
                 if(amr_zdim.eq.1) then
                    iz_c = izz+iz-2
                 else
                    iz_c = 1
                 endif
                 if(amr_cyclic_xyz(3)) then
                    if(iz_c.lt.1) iz_c=amr_grid_nz
                    if(iz_c.gt.amr_grid_nz) iz_c=1
                 endif
                 if(iy_c.gt.amr_grid_ny) then
                    if(amrray_mirror_equator) then
                       iy_c = amr_grid_ny
                    endif
                 endif
                 if((ix_c.ge.1).and.(ix_c.le.amr_grid_nx).and. &
                    (iy_c.ge.1).and.(iy_c.le.amr_grid_ny).and. &
                    (iz_c.ge.1).and.(iz_c.le.amr_grid_nz)) then
                    idx_c = ix_c+((iy_c-1)+(iz_c-1)*amr_grid_ny)*amr_grid_nx
                 else
                    idx_c = 0
                 endif
              endif
              if(idx_c.gt.0) then
                 if(inclstokes) then
                    snu(1:4) = snu(1:4) + sources_cell_snu(idx_c,1:4)
                 else
                    snu(1) = snu(1) + sources_cell_snu(idx_c,1)
                 endif
                 anu = anu + sources_cell_anu(idx_c)
                 if(dc_compute) then
                    dpl = dpl + sources_cell_doppler(idx_c)
                    if(allocated(lines_microturb)) trb = trb + lines_microturb(idx_c)
                    tmp = tmp + gastemp(idx_c)
                    if(lines_profile.eq.1) lor = lor + sources_cell_lorentz(idx_c)
                    do icnt=1,sources_vertex_lines_nractivetot
                       nup(icnt)   = nup(icnt)   + sources_cell_line_nup(icnt,idx_c)
                       ndown(icnt) = ndown(icnt) + sources_cell_line_ndown(icnt,idx_c)
                    enddo
                 endif
                 cnt = cnt + 1
              endif
           enddo
        enddo
     enddo
     if(cnt.ge.1) then
        inv_cnt = 1.d0 / dble(cnt)
        if(inclstokes) then
           snu(1:4) = snu(1:4) * inv_cnt
        else
           snu(1) = snu(1) * inv_cnt
        endif
        anu = anu * inv_cnt
        if(dc_compute) then
           dpl   = dpl * inv_cnt
           trb   = trb * inv_cnt
           tmp   = tmp * inv_cnt
           lor   = lor * inv_cnt
           nup   = nup * inv_cnt
           ndown = ndown * inv_cnt
        endif
     endif
     if(inclstokes) then
        sources_vertex_snu(ivt,1:4) = snu(1:4)
     else
        sources_vertex_snu(ivt,1) = snu(1)
     endif
     sources_vertex_anu(ivt) = anu
     if(dc_compute) then
        sources_vertex_doppler(ivt) = dpl
        sources_vertex_turb(ivt)    = trb
        sources_vertex_temp(ivt)    = tmp
        if(lines_profile.eq.1) sources_vertex_lorentz(ivt) = lor
        do icnt=1,sources_vertex_lines_nractivetot
           sources_vertex_line_nup(icnt,ivt)   = nup(icnt)
           sources_vertex_line_ndown(icnt,ivt) = ndown(icnt)
        enddo
     endif
  enddo
  !$OMP END DO
  if(allocated(nup)) deallocate(nup,ndown)
  !$OMP END PARALLEL
  !
  ! Record Doppler-catching cache signature if freshly computed
  !
  if(dc_compute) then
     sources_vert_dc_dir(1) = dirx
     sources_vert_dc_dir(2) = diry
     sources_vert_dc_dir(3) = dirz
     if(allocated(sources_vert_dc_nact)) deallocate(sources_vert_dc_nact)
     if(allocated(sources_vert_dc_lines)) deallocate(sources_vert_dc_lines)
     allocate(sources_vert_dc_nact(1:lines_nr_species))
     max_act = 0
     do ispec=1,lines_nr_species
        sources_vert_dc_nact(ispec) = active_nrlines(ispec)
        if(active_nrlines(ispec).gt.max_act) max_act = active_nrlines(ispec)
     enddo
     if(max_act.gt.0) then
        allocate(sources_vert_dc_lines(1:max_act,1:lines_nr_species))
        sources_vert_dc_lines(:,:) = 0
        do ispec=1,lines_nr_species
           do il=1,active_nrlines(ispec)
              sources_vert_dc_lines(il,ispec) = active_lines(il,ispec)
           enddo
        enddo
     endif
     sources_vert_dc_valid = .true.
  endif
  !
end subroutine sources_compute_snualphanu_at_vertices


!-------------------------------------------------------------------
!  COMPUTE MULTI-WAVELENGTH CONTINUUM & DOPPLER-CATCHING VERTEX ARRAYS
!  Builds sources_vertex_snu_m(1:nf_v,1:nst,1:nvert), sources_vertex_anu_m(1:nf_v,1:nvert),
!  and (if Doppler-catching) the wavelength-independent vertex arrays ONCE for inu0..inu1.
!-------------------------------------------------------------------
subroutine sources_compute_snualphanu_at_vertices_multi(inu0,inu1,inclstokes)
  implicit none
  integer, intent(in) :: inu0,inu1
  logical, intent(in) :: inclstokes
  integer :: nf_v,nst_v,icell,ivt,ix,iy,iz,cnt,icnt,ispec,il,max_act,ierr,k,ist
  integer :: ixx,iyy,izz,idx_c,ix_c,iy_c,iz_c
  double precision :: dpl,trb,tmp,lor,inv_cnt,r,theta,phi
  double precision :: dirx,diry,dirz
  double precision, allocatable :: cell_snu_m(:,:,:), cell_anu_m(:,:)
  double precision, allocatable :: src(:,:),alp(:),nup(:),ndown(:)
  double precision, allocatable :: snu_acc(:,:), anu_acc(:)
  type(amr_branch), pointer :: b
  logical :: dc_compute,dc_reuse,cont_zero
  !
  if((inu0.lt.1).or.(inu1.gt.sources_nrfreq).or.(inu1.lt.inu0)) then
     write(stdo,*) 'ERROR when computing multi-freq snu and alphanu at vertices: inu out of range.'
     stop
  endif
  if(sources_localobserver) then
     write(stdo,*) 'Local observer for now not possible in second order integration'
     stop
  endif
  !
  nf_v  = inu1 - inu0 + 1
  if(inclstokes) then
     nst_v = 4
  else
     nst_v = 1
  endif
  dirx = ray_cart_dirx
  diry = ray_cart_diry
  dirz = ray_cart_dirz
  !
  cont_zero = sources_catch_doppler_line .and. (.not.rt_incl_dust) .and. &
              (.not.rt_incl_gascont) .and. (.not.rt_incl_userdef_srcalp) .and. &
              (incl_stellarsrc.eq.0)
  !
  dc_reuse = .false.
  if(sources_catch_doppler_line) then
     if(sources_vertex_dc_matches_active()) then
        if((abs(sources_vert_dc_dir(1)-dirx) + abs(sources_vert_dc_dir(2)-diry) + &
            abs(sources_vert_dc_dir(3)-dirz)).lt.1d-14) then
           dc_reuse = .true.
        endif
     endif
  endif
  dc_compute = sources_catch_doppler_line .and. (.not.dc_reuse)
  !
  ! Free any stale multi-freq vertex buffers and configure metadata
  !
  if(allocated(sources_vertex_snu_m)) deallocate(sources_vertex_snu_m)
  if(allocated(sources_vertex_anu_m)) deallocate(sources_vertex_anu_m)
  if(allocated(sources_vertex_anumax)) deallocate(sources_vertex_anumax)
  sources_vertex_multi_active = .false.
  sources_vertex_cont_zero    = cont_zero
  sources_vertex_multi_inu0   = inu0
  sources_vertex_multi_inu1   = inu1
  sources_vertex_multi_nst    = nst_v
  !
  if(cont_zero .and. (.not.dc_compute)) then
     sources_vertex_multi_active = .true.
     return
  endif
  !
  if(.not.cont_zero) then
     allocate(cell_snu_m(1:nf_v,1:nst_v,1:nrcellsmax), &
              cell_anu_m(1:nf_v,1:nrcellsmax),         &
              sources_vertex_snu_m(1:nf_v,1:nst_v,1:amr_nr_vertices), &
              sources_vertex_anu_m(1:nf_v,1:amr_nr_vertices), &
              sources_vertex_anumax(1:amr_nr_vertices), STAT=ierr)
     if(ierr.ne.0) then
        if(allocated(cell_snu_m)) deallocate(cell_snu_m)
        if(allocated(cell_anu_m)) deallocate(cell_anu_m)
        if(allocated(sources_vertex_snu_m)) deallocate(sources_vertex_snu_m)
        if(allocated(sources_vertex_anu_m)) deallocate(sources_vertex_anu_m)
        if(allocated(sources_vertex_anumax)) deallocate(sources_vertex_anumax)
        return
     endif
  endif
  !
  ! Pass 1: Evaluate cell-center values across inu0..inu1 in parallel
  !
  !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(icell,b,ixx,iyy,izz,r,theta,phi,icnt,k,ist,src,alp,nup,ndown)
  ray_cart_dirx = dirx
  ray_cart_diry = diry
  ray_cart_dirz = dirz
  allocate(src(1:sources_nrfreq,1:4))
  allocate(alp(1:sources_nrfreq))
  if(dc_compute) then
     allocate(nup(1:sources_vertex_lines_nractivetot))
     allocate(ndown(1:sources_vertex_lines_nractivetot))
  endif
  !$OMP DO SCHEDULE(GUIDED, 64)
  do icell=1,nrcells
     if(amr_tree_present) then
        ray_index = cellindex(icell)
        b => amr_index_to_leaf(ray_index)%link
        if(.not.associated(b)) stop 3130
        ray_cart_x = amr_finegrid_xc(b%ixyzf(1),1,b%level)
        ray_cart_y = amr_finegrid_xc(b%ixyzf(2),2,b%level)
        ray_cart_z = amr_finegrid_xc(b%ixyzf(3),3,b%level)
     else
        ray_index = icell
        call amr_regular_get_ixyz(ray_index,ixx,iyy,izz)
        ray_cart_x = amr_finegrid_xc(ixx,1,0)
        ray_cart_y = amr_finegrid_xc(iyy,2,0)
        ray_cart_z = amr_finegrid_xc(izz,3,0)
     endif
     if((igrid_coord.ge.100).and.(igrid_coord.lt.200)) then
        r          = ray_cart_x
        theta      = ray_cart_y
        phi        = ray_cart_z
        ray_cart_x = r*sin(theta)*cos(phi)
        ray_cart_y = r*sin(theta)*sin(phi)
        ray_cart_z = r*cos(theta)
     endif
     ray_prev_x = ray_cart_x
     ray_prev_y = ray_cart_y
     ray_prev_z = ray_cart_z
     !
     if(cont_zero) then
        call sources_get_src_alp(inu0,inu0,sources_nrfreq,src,alp,inclstokes,skip_lines=.false.)
     else
        call sources_get_src_alp(inu0,inu1,sources_nrfreq,src,alp,inclstokes,skip_lines=dc_reuse)
        do k=1,nf_v
           cell_anu_m(k,ray_index) = alp(inu0+k-1)
        enddo
        if(sources_interpol_jnu) then
           do ist=1,nst_v
              do k=1,nf_v
                 cell_snu_m(k,ist,ray_index) = src(inu0+k-1,ist) * alp(inu0+k-1)
              enddo
           enddo
        else
           do ist=1,nst_v
              do k=1,nf_v
                 cell_snu_m(k,ist,ray_index) = src(inu0+k-1,ist)
              enddo
           enddo
        endif
     endif
     !
     if(dc_compute) then
        sources_cell_doppler(ray_index) = lines_ray_doppler(1)
        if(lines_profile.eq.1) sources_cell_lorentz(ray_index) = lines_ray_lorentz_delta(1)
        call lines_get_active_nup_ndown(sources_vertex_lines_nractivetot,nup,ndown)
        do icnt=1,sources_vertex_lines_nractivetot
           sources_cell_line_nup(icnt,ray_index)   = nup(icnt)
           sources_cell_line_ndown(icnt,ray_index) = ndown(icnt)
        enddo
     endif
  enddo
  !$OMP END DO
  deallocate(src,alp)
  if(allocated(nup)) deallocate(nup,ndown)
  !$OMP END PARALLEL
  !
  ! Pass 2: Average cell values onto corner vertices in parallel
  !
  !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(ivt,cnt,dpl,trb,tmp,lor,inv_cnt, &
  !$OMP& ixx,iyy,izz,ix,iy,iz,idx_c,ix_c,iy_c,iz_c,icnt,k,ist,nup,ndown,snu_acc,anu_acc)
  if(.not.cont_zero) then
     allocate(snu_acc(1:nf_v,1:nst_v), anu_acc(1:nf_v))
  endif
  if(dc_compute) then
     allocate(nup(1:sources_vertex_lines_nractivetot))
     allocate(ndown(1:sources_vertex_lines_nractivetot))
  endif
  !$OMP DO SCHEDULE(GUIDED)
  do ivt=1,amr_nr_vertices
     cnt = 0
     if(.not.cont_zero) then
        snu_acc(:,:) = 0.d0
        anu_acc(:)   = 0.d0
     endif
     if(dc_compute) then
        dpl      = 0.d0
        trb      = 0.d0
        tmp      = 0.d0
        lor      = 0.d0
        nup(:)   = 0.d0
        ndown(:) = 0.d0
     endif
     if(.not.amr_tree_present) then
        call amr_regular_get_vertex_ixyz(ivt,ixx,iyy,izz)
     endif
     do iz=1,1+amr_zdim
        do iy=1,1+amr_ydim
           do ix=1,1+amr_xdim
              if(amr_tree_present) then
                 if(associated(amr_vertex_cells(ix,iy,iz,ivt)%link)) then
                    idx_c = amr_vertex_cells(ix,iy,iz,ivt)%link%leafindex
                 else
                    idx_c = 0
                 endif
              else
                 if(amr_xdim.eq.1) then; ix_c = ixx+ix-2; else; ix_c = 1; endif
                 if(amr_ydim.eq.1) then; iy_c = iyy+iy-2; else; iy_c = 1; endif
                 if(amr_zdim.eq.1) then; iz_c = izz+iz-2; else; iz_c = 1; endif
                 if(amr_cyclic_xyz(3)) then
                    if(iz_c.lt.1) iz_c = amr_grid_nz
                    if(iz_c.gt.amr_grid_nz) iz_c = 1
                 endif
                 if(iy_c.gt.amr_grid_ny) then
                    if(amrray_mirror_equator) iy_c = amr_grid_ny
                 endif
                 if((ix_c.ge.1).and.(ix_c.le.amr_grid_nx).and. &
                    (iy_c.ge.1).and.(iy_c.le.amr_grid_ny).and. &
                    (iz_c.ge.1).and.(iz_c.le.amr_grid_nz)) then
                    idx_c = ix_c+((iy_c-1)+(iz_c-1)*amr_grid_ny)*amr_grid_nx
                 else
                    idx_c = 0
                 endif
              endif
              if(idx_c.gt.0) then
                 if(.not.cont_zero) then
                    do ist=1,nst_v
                       do k=1,nf_v
                          snu_acc(k,ist) = snu_acc(k,ist) + cell_snu_m(k,ist,idx_c)
                       enddo
                    enddo
                    do k=1,nf_v
                       anu_acc(k) = anu_acc(k) + cell_anu_m(k,idx_c)
                    enddo
                 endif
                 if(dc_compute) then
                    dpl = dpl + sources_cell_doppler(idx_c)
                    if(allocated(lines_microturb)) trb = trb + lines_microturb(idx_c)
                    tmp = tmp + gastemp(idx_c)
                    if(lines_profile.eq.1) lor = lor + sources_cell_lorentz(idx_c)
                    do icnt=1,sources_vertex_lines_nractivetot
                       nup(icnt)   = nup(icnt)   + sources_cell_line_nup(icnt,idx_c)
                       ndown(icnt) = ndown(icnt) + sources_cell_line_ndown(icnt,idx_c)
                    enddo
                 endif
                 cnt = cnt + 1
              endif
           enddo
        enddo
     enddo
     if(cnt.ge.1) then
        inv_cnt = 1.d0 / dble(cnt)
        if(.not.cont_zero) then
           do ist=1,nst_v
              do k=1,nf_v
                 sources_vertex_snu_m(k,ist,ivt) = snu_acc(k,ist) * inv_cnt
              enddo
           enddo
           sources_vertex_anumax(ivt) = 0.d0
           do k=1,nf_v
              sources_vertex_anu_m(k,ivt) = anu_acc(k) * inv_cnt
              if(sources_vertex_anu_m(k,ivt).gt.sources_vertex_anumax(ivt)) then
                 sources_vertex_anumax(ivt) = sources_vertex_anu_m(k,ivt)
              endif
           enddo
        endif
        if(dc_compute) then
           sources_vertex_doppler(ivt) = dpl * inv_cnt
           sources_vertex_turb(ivt)    = trb * inv_cnt
           sources_vertex_temp(ivt)    = tmp * inv_cnt
           if(lines_profile.eq.1) sources_vertex_lorentz(ivt) = lor * inv_cnt
           do icnt=1,sources_vertex_lines_nractivetot
              sources_vertex_line_nup(icnt,ivt)   = nup(icnt) * inv_cnt
              sources_vertex_line_ndown(icnt,ivt) = ndown(icnt) * inv_cnt
           enddo
        endif
     else
        if(.not.cont_zero) then
           sources_vertex_snu_m(1:nf_v,1:nst_v,ivt) = 0.d0
           sources_vertex_anu_m(1:nf_v,ivt)         = 0.d0
           sources_vertex_anumax(ivt)               = 0.d0
        endif
        if(dc_compute) then
           sources_vertex_doppler(ivt) = 0.d0
           sources_vertex_turb(ivt)    = 0.d0
           sources_vertex_temp(ivt)    = 0.d0
           if(lines_profile.eq.1) sources_vertex_lorentz(ivt) = 0.d0
           sources_vertex_line_nup(1:sources_vertex_lines_nractivetot,ivt)   = 0.d0
           sources_vertex_line_ndown(1:sources_vertex_lines_nractivetot,ivt) = 0.d0
        endif
     endif
  enddo
  !$OMP END DO
  if(allocated(snu_acc)) deallocate(snu_acc,anu_acc)
  if(allocated(nup)) deallocate(nup,ndown)
  !$OMP END PARALLEL
  !
  if(allocated(cell_snu_m)) deallocate(cell_snu_m)
  if(allocated(cell_anu_m)) deallocate(cell_anu_m)
  !
  if(dc_compute) then
     sources_vert_dc_dir(1) = dirx
     sources_vert_dc_dir(2) = diry
     sources_vert_dc_dir(3) = dirz
     if(allocated(sources_vert_dc_nact)) deallocate(sources_vert_dc_nact)
     if(allocated(sources_vert_dc_lines)) deallocate(sources_vert_dc_lines)
     allocate(sources_vert_dc_nact(1:lines_nr_species))
     max_act = 0
     do ispec=1,lines_nr_species
        sources_vert_dc_nact(ispec) = active_nrlines(ispec)
        if(active_nrlines(ispec).gt.max_act) max_act = active_nrlines(ispec)
     enddo
     if(max_act.gt.0) then
        allocate(sources_vert_dc_lines(1:max_act,1:lines_nr_species))
        sources_vert_dc_lines(:,:) = 0
        do ispec=1,lines_nr_species
           do il=1,active_nrlines(ispec)
              sources_vert_dc_lines(il,ispec) = active_lines(il,ispec)
           enddo
        enddo
     endif
     sources_vert_dc_valid = .true.
  endif
  sources_vertex_multi_active = .true.
end subroutine sources_compute_snualphanu_at_vertices_multi


!-------------------------------------------------------------------------
!             DO LINEAR INTERPOLATION OF ALPHA AND SOURCE
!
! This subroutine does the bilinear interpolation of the s_nu and alpha_nu
! (snu and anu) at the cell interfaces, based on the values at the cell
! corners (vertices).
!
! NOTE: If sources_interpol_jnu is set, then snu = jnu rather than the
!       source function jnu/anu. 
! 
! NOTE: This routine also uses information from the latest call to
!       amrray_find_next_location_***() to determine on which cell 
!       interface we are currently.
!-------------------------------------------------------------------------
subroutine sources_eval_vertex_weights(x_in,y_in,z_in,is_spher,nverts,ivts,ws)
  implicit none
  double precision, intent(in) :: x_in,y_in,z_in
  logical, intent(in) :: is_spher
  integer, intent(out) :: nverts, ivts(1:8)
  double precision, intent(out) :: ws(1:8)
  integer :: index,icross,ixx,iyy,izz,lev,nnx,nny
  double precision :: x,y,z,x0,x1,y0,y1,z0,z1,r
  double precision :: epsx,epsx1,epsy,epsy1,epsz,epsz1
  logical :: need_x,need_y,need_z
  type(amr_branch), pointer :: a
  !
  nnx = amr_grid_nx + amr_xdim
  nny = amr_grid_ny + amr_ydim
  if(amrray_icross.gt.0) then
     index  = ray_index
     icross = amrray_icross
  elseif(amrray_icross.lt.0) then
     index  = ray_indexnext
     icross = -amrray_icross
  else
     if(ray_index.le.0) then
        nverts = 0
        return
     else
        index  = ray_index
        icross = 0
     endif
  endif
  if(index.le.0) then
     write(stdo,*) 'ERROR in srcalp interpol: index le 0'
     stop
  endif
  !
  ! Selective Cartesian->Spherical conversion (skips unused acos/atan2 on cell walls & 2D grids)
  !
  if(is_spher) then
     need_x = (amr_xdim.eq.1) .and. ((icross.eq.0).or.(icross.ge.3))
     need_y = (amr_ydim.eq.1) .and. ((icross.le.2).or.(icross.ge.5))
     need_z = (amr_zdim.eq.1) .and. (icross.le.4)
     x = 0.d0; y = 0.d0; z = 0.d0
     if(need_x .or. (need_y .and. (z_in.ne.0.d0))) then
        r = sqrt(x_in*x_in + y_in*y_in + z_in*z_in)
        if(need_x) x = r
     endif
     if(need_y) then
        if(z_in.eq.0.d0) then
           y = pihalf
        else
           y = acos(z_in / (r + 1d-199))
        endif
     endif
     if(need_z) then
        if(x_in.eq.0.d0) then
           if(y_in.ge.0.d0) then
              z = pihalf
           else
              z = 3.d0*pihalf
           endif
        else
           z = atan(y_in / x_in)
           if(x_in.gt.0.d0) then
              if(y_in.lt.0.d0) z = z + twopi
           else
              z = z + pi
           endif
        endif
        if((z.lt.0.d0).or.(z.gt.twopi)) stop 1319
     endif
  else
     x = x_in; y = y_in; z = z_in
  endif
  !
  ! Locate cell finegrid indices (ixx, iyy, izz, lev)
  !
  if(amr_tree_present) then
     if(amrray_leaf_flat_ready.and.(index.le.amrray_leaf_nmax)) then
        ixx = amrray_leaf_info(1,index)
        iyy = amrray_leaf_info(2,index)
        izz = amrray_leaf_info(3,index)
        lev = amrray_leaf_info(4,index)
     else
        nullify(a)
        if(amrray_icross.ge.0) then
           if(associated(amrray_cell)) then
              if(amrray_cell%leafindex.eq.index) a => amrray_cell
           endif
        else
           if(associated(amrray_nextcell)) then
              if(amrray_nextcell%leafindex.eq.index) a => amrray_nextcell
           endif
        endif
        if(.not.associated(a)) then
           a => amr_index_to_leaf(index)%link
           if(.not.associated(a)) then
              write(stdo,*) 'ERROR in srcalp interpol: link to leaf not associated'
              stop
           endif
        endif
        ixx = a%ixyzf(1); iyy = a%ixyzf(2); izz = a%ixyzf(3); lev = a%level
     endif
  else
     lev = 0
     if((amrray_icross.ge.0).and.(amrray_ix_curr.gt.0).and. &
        (amrray_ix_curr+((amrray_iy_curr-1)+(amrray_iz_curr-1)*amr_grid_ny)*amr_grid_nx.eq.index)) then
        ixx = amrray_ix_curr; iyy = amrray_iy_curr; izz = amrray_iz_curr
     elseif((amrray_icross.lt.0).and.(amrray_ix_next.gt.0).and. &
        (amrray_ix_next+((amrray_iy_next-1)+(amrray_iz_next-1)*amr_grid_ny)*amr_grid_nx.eq.index)) then
        ixx = amrray_ix_next; iyy = amrray_iy_next; izz = amrray_iz_next
     else
        call amr_regular_get_ixyz(index,ixx,iyy,izz)
     endif
  endif
  !
  ! Unwrap the periodic azimuth relative to the cell being interpolated.
  if(is_spher.and.amr_cyclic_xyz(3).and.(amr_zdim.eq.1).and.(icross.le.4)) then
     z0 = amr_finegrid_xc(izz,3,lev)
     if(z-z0.gt.pi) z = z - twopi
     if(z-z0.lt.-pi) z = z + twopi
  endif
  select case(icross)
  case(0)
     if(amr_xdim.eq.1) then
        x0 = amr_finegrid_xi(ixx,1,lev)
        epsx = (x-x0) * amr_finegrid_invdxi(ixx,1,lev); epsx1 = 1.d0-epsx
        if((epsx.lt.-1d-6).or.(epsx.gt.1.000001d0)) stop 2091
     else
        epsx = 0.d0; epsx1 = 1.d0
     endif
     if(amr_ydim.eq.1) then
        y0 = amr_finegrid_xi(iyy,2,lev)
        epsy = (y-y0) * amr_finegrid_invdxi(iyy,2,lev); epsy1 = 1.d0-epsy
        if((epsy.lt.-1d-6).or.(epsy.gt.1.000001d0)) stop 2091
     else
        epsy = 0.d0; epsy1 = 1.d0
     endif
     if(amr_zdim.eq.1) then
        z0 = amr_finegrid_xi(izz,3,lev)
        epsz = (z-z0) * amr_finegrid_invdxi(izz,3,lev); epsz1 = 1.d0-epsz
        if((epsz.lt.-1d-6).or.(epsz.gt.1.000001d0)) stop 2092
     else
        epsz = 0.d0; epsz1 = 1.d0
     endif
     if(amr_zdim.eq.0) then
        nverts = 4
        if(amr_tree_present) then
           ivts(1) = amr_cell_corners(1,1,1,index)
           ivts(2) = amr_cell_corners(1,1+amr_ydim,1,index)
           ivts(3) = amr_cell_corners(1+amr_xdim,1,1,index)
           ivts(4) = amr_cell_corners(1+amr_xdim,1+amr_ydim,1,index)
        else
           ivts(1) = ixx+((iyy-1)+(izz-1)*nny)*nnx
           ivts(2) = ixx+((iyy-1+amr_ydim)+(izz-1)*nny)*nnx
           ivts(3) = ixx+amr_xdim+((iyy-1)+(izz-1)*nny)*nnx
           ivts(4) = ixx+amr_xdim+((iyy-1+amr_ydim)+(izz-1)*nny)*nnx
        endif
        ws(1) = epsx1*epsy1; ws(2) = epsx1*epsy
        ws(3) = epsx*epsy1;  ws(4) = epsx*epsy
     else
        nverts = 8
        if(amr_tree_present) then
           ivts(1) = amr_cell_corners(1,1,1,index)
           ivts(2) = amr_cell_corners(1,1+amr_ydim,1,index)
           ivts(3) = amr_cell_corners(1,1,1+amr_zdim,index)
           ivts(4) = amr_cell_corners(1,1+amr_ydim,1+amr_zdim,index)
           ivts(5) = amr_cell_corners(1+amr_xdim,1,1,index)
           ivts(6) = amr_cell_corners(1+amr_xdim,1+amr_ydim,1,index)
           ivts(7) = amr_cell_corners(1+amr_xdim,1,1+amr_zdim,index)
           ivts(8) = amr_cell_corners(1+amr_xdim,1+amr_ydim,1+amr_zdim,index)
        else
           ivts(1) = ixx+((iyy-1)+(izz-1)*nny)*nnx
           ivts(2) = ixx+((iyy-1+amr_ydim)+(izz-1)*nny)*nnx
           ivts(3) = ixx+((iyy-1)+(izz-1+amr_zdim)*nny)*nnx
           ivts(4) = ixx+((iyy-1+amr_ydim)+(izz-1+amr_zdim)*nny)*nnx
           ivts(5) = ixx+amr_xdim+((iyy-1)+(izz-1)*nny)*nnx
           ivts(6) = ixx+amr_xdim+((iyy-1+amr_ydim)+(izz-1)*nny)*nnx
           ivts(7) = ixx+amr_xdim+((iyy-1)+(izz-1+amr_zdim)*nny)*nnx
           ivts(8) = ixx+amr_xdim+((iyy-1+amr_ydim)+(izz-1+amr_zdim)*nny)*nnx
        endif
        ws(1) = epsx1*epsz1*epsy1; ws(2) = epsx1*epsz1*epsy
        ws(3) = epsx1*epsz*epsy1;  ws(4) = epsx1*epsz*epsy
        ws(5) = epsx*epsz1*epsy1;  ws(6) = epsx*epsz1*epsy
        ws(7) = epsx*epsz*epsy1;   ws(8) = epsx*epsz*epsy
     endif
  case(1,2)
     if(amr_ydim.eq.1) then
        y0 = amr_finegrid_xi(iyy,2,lev)
        epsy = (y-y0) * amr_finegrid_invdxi(iyy,2,lev); epsy1 = 1.d0-epsy
        if((epsy.lt.-1d-6).or.(epsy.gt.1.000001d0)) stop 2091
     else
        epsy = 0.d0; epsy1 = 1.d0
     endif
     if(amr_zdim.eq.0) then
        nverts = 2
        if(amr_tree_present) then
           ivts(1) = amr_cell_corners(icross,1,1,index)
           ivts(2) = amr_cell_corners(icross,1+amr_ydim,1,index)
        else
           ivts(1) = ixx+(icross-1)*amr_xdim+((iyy-1)+(izz-1)*nny)*nnx
           ivts(2) = ixx+(icross-1)*amr_xdim+((iyy-1+amr_ydim)+(izz-1)*nny)*nnx
        endif
        ws(1) = epsy1; ws(2) = epsy
     else
        z0 = amr_finegrid_xi(izz,3,lev)
        epsz = (z-z0) * amr_finegrid_invdxi(izz,3,lev); epsz1 = 1.d0-epsz
        if((epsz.lt.-1d-6).or.(epsz.gt.1.000001d0)) stop 2092
        nverts = 4
        if(amr_tree_present) then
           ivts(1) = amr_cell_corners(icross,1,1,index)
           ivts(2) = amr_cell_corners(icross,1+amr_ydim,1,index)
           ivts(3) = amr_cell_corners(icross,1,1+amr_zdim,index)
           ivts(4) = amr_cell_corners(icross,1+amr_ydim,1+amr_zdim,index)
        else
           ivts(1) = ixx+(icross-1)*amr_xdim+((iyy-1)+(izz-1)*nny)*nnx
           ivts(2) = ixx+(icross-1)*amr_xdim+((iyy-1+amr_ydim)+(izz-1)*nny)*nnx
           ivts(3) = ixx+(icross-1)*amr_xdim+((iyy-1)+(izz-1+amr_zdim)*nny)*nnx
           ivts(4) = ixx+(icross-1)*amr_xdim+((iyy-1+amr_ydim)+(izz-1+amr_zdim)*nny)*nnx
        endif
        ws(1) = epsz1*epsy1; ws(2) = epsz1*epsy
        ws(3) = epsz*epsy1;  ws(4) = epsz*epsy
     endif
  case(3,4)
     if(amr_xdim.eq.1) then
        x0 = amr_finegrid_xi(ixx,1,lev)
        epsx = (x-x0) * amr_finegrid_invdxi(ixx,1,lev); epsx1 = 1.d0-epsx
        if((epsx.lt.-1d-6).or.(epsx.gt.1.000001d0)) stop 2091
     else
        epsx = 0.d0; epsx1 = 1.d0
     endif
     if(amr_zdim.eq.0) then
        nverts = 2
        if(amr_tree_present) then
           ivts(1) = amr_cell_corners(1,icross-2,1,index)
           ivts(2) = amr_cell_corners(1+amr_xdim,icross-2,1,index)
        else
           ivts(1) = ixx+((iyy-1+(icross-3)*amr_ydim)+(izz-1)*nny)*nnx
           ivts(2) = ixx+amr_xdim+((iyy-1+(icross-3)*amr_ydim)+(izz-1)*nny)*nnx
        endif
        ws(1) = epsx1; ws(2) = epsx
     else
        z0 = amr_finegrid_xi(izz,3,lev)
        epsz = (z-z0) * amr_finegrid_invdxi(izz,3,lev); epsz1 = 1.d0-epsz
        if((epsz.lt.-1d-6).or.(epsz.gt.1.000001d0)) stop 2092
        nverts = 4
        if(amr_tree_present) then
           ivts(1) = amr_cell_corners(1,icross-2,1,index)
           ivts(2) = amr_cell_corners(1+amr_xdim,icross-2,1,index)
           ivts(3) = amr_cell_corners(1,icross-2,1+amr_zdim,index)
           ivts(4) = amr_cell_corners(1+amr_xdim,icross-2,1+amr_zdim,index)
        else
           ivts(1) = ixx+((iyy-1+(icross-3)*amr_ydim)+(izz-1)*nny)*nnx
           ivts(2) = ixx+amr_xdim+((iyy-1+(icross-3)*amr_ydim)+(izz-1)*nny)*nnx
           ivts(3) = ixx+((iyy-1+(icross-3)*amr_ydim)+(izz-1+amr_zdim)*nny)*nnx
           ivts(4) = ixx+amr_xdim+((iyy-1+(icross-3)*amr_ydim)+(izz-1+amr_zdim)*nny)*nnx
        endif
        ws(1) = epsz1*epsx1; ws(2) = epsz1*epsx
        ws(3) = epsz*epsx1;  ws(4) = epsz*epsx
     endif
  case(5,6)
     if(amr_xdim.eq.1) then
        x0 = amr_finegrid_xi(ixx,1,lev)
        epsx = (x-x0) * amr_finegrid_invdxi(ixx,1,lev); epsx1 = 1.d0-epsx
        if((epsx.lt.-1d-6).or.(epsx.gt.1.000001d0)) stop 2091
     else
        epsx = 0.d0; epsx1 = 1.d0
     endif
     if(amr_ydim.eq.1) then
        y0 = amr_finegrid_xi(iyy,2,lev)
        epsy = (y-y0) * amr_finegrid_invdxi(iyy,2,lev); epsy1 = 1.d0-epsy
        if((epsy.lt.-1d-6).or.(epsy.gt.1.000001d0)) stop 2092
     else
        epsy = 0.d0; epsy1 = 1.d0
     endif
     nverts = 4
     if(amr_tree_present) then
        ivts(1) = amr_cell_corners(1,1,icross-4,index)
        ivts(2) = amr_cell_corners(1+amr_xdim,1,icross-4,index)
        ivts(3) = amr_cell_corners(1,1+amr_ydim,icross-4,index)
        ivts(4) = amr_cell_corners(1+amr_xdim,1+amr_ydim,icross-4,index)
     else
        ivts(1) = ixx+((iyy-1)+(izz-1+(icross-5)*amr_zdim)*nny)*nnx
        ivts(2) = ixx+amr_xdim+((iyy-1)+(izz-1+(icross-5)*amr_zdim)*nny)*nnx
        ivts(3) = ixx+((iyy-1+amr_ydim)+(izz-1+(icross-5)*amr_zdim)*nny)*nnx
        ivts(4) = ixx+amr_xdim+((iyy-1+amr_ydim)+(izz-1+(icross-5)*amr_zdim)*nny)*nnx
     endif
     ws(1) = epsy1*epsx1; ws(2) = epsy1*epsx
     ws(3) = epsy*epsx1;  ws(4) = epsy*epsx
  end select
end subroutine sources_eval_vertex_weights


subroutine sources_find_srcalp_interpol(x,y,z,snu,anu,inclstokes,is_spher)
  implicit none
  double precision :: x,y,z,snu(1:4),anu
  logical :: inclstokes
  logical, optional, intent(in) :: is_spher
  logical :: sph
  integer :: nverts, ivts(1:8), iv
  double precision :: ws(1:8), w1, w2, w3, w4
  !
  sph = .false.
  if(present(is_spher)) sph = is_spher
  call sources_eval_vertex_weights(x,y,z,sph,nverts,ivts,ws)
  if(nverts.eq.0) then
     snu(1:4) = 0.d0
     anu      = 1d-99
     return
  elseif(nverts.eq.2) then
     w1 = ws(1); w2 = ws(2)
     if(inclstokes) then
        snu(1:4) = w1*sources_vertex_snu(ivts(1),1:4) + w2*sources_vertex_snu(ivts(2),1:4)
     else
        snu(1)   = w1*sources_vertex_snu(ivts(1),1) + w2*sources_vertex_snu(ivts(2),1)
     endif
     anu = w1*sources_vertex_anu(ivts(1)) + w2*sources_vertex_anu(ivts(2))
     if(sources_catch_doppler_line) then
        sources_local_doppler_curr      = w1*sources_vertex_doppler(ivts(1)) + w2*sources_vertex_doppler(ivts(2))
        sources_local_turb_curr         = w1*sources_vertex_turb(ivts(1))    + w2*sources_vertex_turb(ivts(2))
        sources_local_temp_curr         = w1*sources_vertex_temp(ivts(1))    + w2*sources_vertex_temp(ivts(2))
        sources_local_line_nup_curr(:)  = w1*sources_vertex_line_nup(:,ivts(1))   + w2*sources_vertex_line_nup(:,ivts(2))
        sources_local_line_ndown_curr(:)= w1*sources_vertex_line_ndown(:,ivts(1)) + w2*sources_vertex_line_ndown(:,ivts(2))
     endif
  elseif(nverts.eq.4) then
     w1 = ws(1); w2 = ws(2); w3 = ws(3); w4 = ws(4)
     if(inclstokes) then
        snu(1:4) = w1*sources_vertex_snu(ivts(1),1:4) + w2*sources_vertex_snu(ivts(2),1:4) + &
                   w3*sources_vertex_snu(ivts(3),1:4) + w4*sources_vertex_snu(ivts(4),1:4)
     else
        snu(1)   = w1*sources_vertex_snu(ivts(1),1) + w2*sources_vertex_snu(ivts(2),1) + &
                   w3*sources_vertex_snu(ivts(3),1) + w4*sources_vertex_snu(ivts(4),1)
     endif
     anu = w1*sources_vertex_anu(ivts(1)) + w2*sources_vertex_anu(ivts(2)) + &
           w3*sources_vertex_anu(ivts(3)) + w4*sources_vertex_anu(ivts(4))
     if(sources_catch_doppler_line) then
        sources_local_doppler_curr      = w1*sources_vertex_doppler(ivts(1)) + w2*sources_vertex_doppler(ivts(2)) + &
                                          w3*sources_vertex_doppler(ivts(3)) + w4*sources_vertex_doppler(ivts(4))
        sources_local_turb_curr         = w1*sources_vertex_turb(ivts(1))    + w2*sources_vertex_turb(ivts(2))    + &
                                          w3*sources_vertex_turb(ivts(3))    + w4*sources_vertex_turb(ivts(4))
        sources_local_temp_curr         = w1*sources_vertex_temp(ivts(1))    + w2*sources_vertex_temp(ivts(2))    + &
                                          w3*sources_vertex_temp(ivts(3))    + w4*sources_vertex_temp(ivts(4))
        sources_local_line_nup_curr(:)  = w1*sources_vertex_line_nup(:,ivts(1))   + w2*sources_vertex_line_nup(:,ivts(2))   + &
                                          w3*sources_vertex_line_nup(:,ivts(3))   + w4*sources_vertex_line_nup(:,ivts(4))
        sources_local_line_ndown_curr(:)= w1*sources_vertex_line_ndown(:,ivts(1)) + w2*sources_vertex_line_ndown(:,ivts(2)) + &
                                          w3*sources_vertex_line_ndown(:,ivts(3)) + w4*sources_vertex_line_ndown(:,ivts(4))
     endif
  else
     if(inclstokes) then
        snu(1:4) = 0.d0
        do iv=1,nverts
           snu(1:4) = snu(1:4) + ws(iv)*sources_vertex_snu(ivts(iv),1:4)
        enddo
     else
        snu(1) = 0.d0
        do iv=1,nverts
           snu(1) = snu(1) + ws(iv)*sources_vertex_snu(ivts(iv),1)
        enddo
     endif
     anu = 0.d0
     do iv=1,nverts
        anu = anu + ws(iv)*sources_vertex_anu(ivts(iv))
     enddo
     if(sources_catch_doppler_line) then
        sources_local_doppler_curr      = 0.d0
        sources_local_turb_curr         = 0.d0
        sources_local_temp_curr         = 0.d0
        sources_local_line_nup_curr(:)  = 0.d0
        sources_local_line_ndown_curr(:)= 0.d0
        do iv=1,nverts
           w1 = ws(iv)
           sources_local_doppler_curr      = sources_local_doppler_curr      + w1*sources_vertex_doppler(ivts(iv))
           sources_local_turb_curr         = sources_local_turb_curr         + w1*sources_vertex_turb(ivts(iv))
           sources_local_temp_curr         = sources_local_temp_curr         + w1*sources_vertex_temp(ivts(iv))
           sources_local_line_nup_curr(:)  = sources_local_line_nup_curr(:)  + w1*sources_vertex_line_nup(:,ivts(iv))
           sources_local_line_ndown_curr(:)= sources_local_line_ndown_curr(:)+ w1*sources_vertex_line_ndown(:,ivts(iv))
        enddo
     endif
  endif
  if(sources_catch_doppler_line.and.(lines_profile.eq.1)) &
       lines_ray_lorentz_delta(1) = dot_product(ws(1:nverts),sources_vertex_lorentz(ivts(1:nverts)))
end subroutine sources_find_srcalp_interpol


subroutine sources_find_srcalp_interpol_multi(x,y,z,is_spher,nf_m,snu_m,anu_m,inclstokes,anu_max_out)
  implicit none
  double precision, intent(in) :: x,y,z
  logical, intent(in) :: is_spher, inclstokes
  integer, intent(in) :: nf_m
  double precision, intent(out) :: snu_m(1:nf_m,1:4), anu_m(1:nf_m)
  double precision, optional, intent(out) :: anu_max_out
  integer :: nverts, ivts(1:8), iv, k, ist, nst, iv1, iv2, iv3, iv4
  double precision :: ws(1:8), w1, w2, w3, w4, amax_loc
  !
  call sources_eval_vertex_weights(x,y,z,is_spher,nverts,ivts,ws)
  if(inclstokes) then
     nst = 4
  else
     nst = 1
  endif
  if(nverts.eq.0) then
     snu_m(1:nf_m,1:nst) = 0.d0
     anu_m(1:nf_m)       = 1d-99
     if(present(anu_max_out)) anu_max_out = 1d-99
     return
  endif
  !
  amax_loc = 0.d0
  if(sources_vertex_cont_zero) then
     snu_m(1:nf_m,1:nst) = 0.d0
     anu_m(1:nf_m)       = 0.d0
  elseif(nverts.eq.2) then
     w1 = ws(1); w2 = ws(2)
     iv1 = ivts(1); iv2 = ivts(2)
     amax_loc = abs(w1)*sources_vertex_anumax(iv1) + abs(w2)*sources_vertex_anumax(iv2)
     if(nst.eq.1) then
        !$OMP SIMD
        do k=1,nf_m
           snu_m(k,1) = w1*sources_vertex_snu_m(k,1,iv1) + w2*sources_vertex_snu_m(k,1,iv2)
           anu_m(k)   = w1*sources_vertex_anu_m(k,iv1)   + w2*sources_vertex_anu_m(k,iv2)
        enddo
     else
        do ist=1,nst
           !$OMP SIMD
           do k=1,nf_m
              snu_m(k,ist) = w1*sources_vertex_snu_m(k,ist,iv1) + w2*sources_vertex_snu_m(k,ist,iv2)
           enddo
        enddo
        !$OMP SIMD
        do k=1,nf_m
           anu_m(k) = w1*sources_vertex_anu_m(k,iv1) + w2*sources_vertex_anu_m(k,iv2)
        enddo
     endif
  elseif(nverts.eq.4) then
     w1 = ws(1); w2 = ws(2); w3 = ws(3); w4 = ws(4)
     iv1 = ivts(1); iv2 = ivts(2); iv3 = ivts(3); iv4 = ivts(4)
     amax_loc = abs(w1)*sources_vertex_anumax(iv1) + abs(w2)*sources_vertex_anumax(iv2) + &
                abs(w3)*sources_vertex_anumax(iv3) + abs(w4)*sources_vertex_anumax(iv4)
     if(nst.eq.1) then
        !$OMP SIMD
        do k=1,nf_m
           snu_m(k,1) = w1*sources_vertex_snu_m(k,1,iv1) + w2*sources_vertex_snu_m(k,1,iv2) + &
                        w3*sources_vertex_snu_m(k,1,iv3) + w4*sources_vertex_snu_m(k,1,iv4)
           anu_m(k)   = w1*sources_vertex_anu_m(k,iv1)   + w2*sources_vertex_anu_m(k,iv2) + &
                        w3*sources_vertex_anu_m(k,iv3)   + w4*sources_vertex_anu_m(k,iv4)
        enddo
     else
        do ist=1,nst
           !$OMP SIMD
           do k=1,nf_m
              snu_m(k,ist) = w1*sources_vertex_snu_m(k,ist,iv1) + w2*sources_vertex_snu_m(k,ist,iv2) + &
                             w3*sources_vertex_snu_m(k,ist,iv3) + w4*sources_vertex_snu_m(k,ist,iv4)
           enddo
        enddo
        !$OMP SIMD
        do k=1,nf_m
           anu_m(k) = w1*sources_vertex_anu_m(k,iv1) + w2*sources_vertex_anu_m(k,iv2) + &
                      w3*sources_vertex_anu_m(k,iv3) + w4*sources_vertex_anu_m(k,iv4)
        enddo
     endif
  else
     snu_m(1:nf_m,1:nst) = 0.d0
     anu_m(1:nf_m)       = 0.d0
     do iv=1,nverts
        w1  = ws(iv)
        iv1 = ivts(iv)
        amax_loc = amax_loc + abs(w1)*sources_vertex_anumax(iv1)
        do ist=1,nst
           !$OMP SIMD
           do k=1,nf_m
              snu_m(k,ist) = snu_m(k,ist) + w1*sources_vertex_snu_m(k,ist,iv1)
           enddo
        enddo
        !$OMP SIMD
        do k=1,nf_m
           anu_m(k) = anu_m(k) + w1*sources_vertex_anu_m(k,iv1)
        enddo
     enddo
  endif
  if(present(anu_max_out)) anu_max_out = amax_loc
  !
  if(sources_catch_doppler_line) then
     if(lines_profile.eq.1) &
          lines_ray_lorentz_delta(1) = dot_product(ws(1:nverts),sources_vertex_lorentz(ivts(1:nverts)))
     if(nverts.eq.2) then
        w1 = ws(1); w2 = ws(2)
        sources_local_doppler_curr       = w1*sources_vertex_doppler(ivts(1)) + w2*sources_vertex_doppler(ivts(2))
        sources_local_turb_curr          = w1*sources_vertex_turb(ivts(1))    + w2*sources_vertex_turb(ivts(2))
        sources_local_temp_curr          = w1*sources_vertex_temp(ivts(1))    + w2*sources_vertex_temp(ivts(2))
        sources_local_line_nup_curr(:)   = w1*sources_vertex_line_nup(:,ivts(1))   + w2*sources_vertex_line_nup(:,ivts(2))
        sources_local_line_ndown_curr(:) = w1*sources_vertex_line_ndown(:,ivts(1)) + w2*sources_vertex_line_ndown(:,ivts(2))
     elseif(nverts.eq.4) then
        w1 = ws(1); w2 = ws(2); w3 = ws(3); w4 = ws(4)
        sources_local_doppler_curr       = w1*sources_vertex_doppler(ivts(1)) + w2*sources_vertex_doppler(ivts(2)) + &
                                           w3*sources_vertex_doppler(ivts(3)) + w4*sources_vertex_doppler(ivts(4))
        sources_local_turb_curr          = w1*sources_vertex_turb(ivts(1))    + w2*sources_vertex_turb(ivts(2))    + &
                                           w3*sources_vertex_turb(ivts(3))    + w4*sources_vertex_turb(ivts(4))
        sources_local_temp_curr          = w1*sources_vertex_temp(ivts(1))    + w2*sources_vertex_temp(ivts(2))    + &
                                           w3*sources_vertex_temp(ivts(3))    + w4*sources_vertex_temp(ivts(4))
        sources_local_line_nup_curr(:)   = w1*sources_vertex_line_nup(:,ivts(1))   + w2*sources_vertex_line_nup(:,ivts(2))   + &
                                           w3*sources_vertex_line_nup(:,ivts(3))   + w4*sources_vertex_line_nup(:,ivts(4))
        sources_local_line_ndown_curr(:) = w1*sources_vertex_line_ndown(:,ivts(1)) + w2*sources_vertex_line_ndown(:,ivts(2)) + &
                                           w3*sources_vertex_line_ndown(:,ivts(3)) + w4*sources_vertex_line_ndown(:,ivts(4))
     else
        sources_local_doppler_curr       = 0.d0
        sources_local_turb_curr          = 0.d0
        sources_local_temp_curr          = 0.d0
        sources_local_line_nup_curr(:)   = 0.d0
        sources_local_line_ndown_curr(:) = 0.d0
        do iv=1,nverts
           w1 = ws(iv)
           sources_local_doppler_curr       = sources_local_doppler_curr       + w1*sources_vertex_doppler(ivts(iv))
           sources_local_turb_curr          = sources_local_turb_curr          + w1*sources_vertex_turb(ivts(iv))
           sources_local_temp_curr          = sources_local_temp_curr          + w1*sources_vertex_temp(ivts(iv))
           sources_local_line_nup_curr(:)   = sources_local_line_nup_curr(:)   + w1*sources_vertex_line_nup(:,ivts(iv))
           sources_local_line_ndown_curr(:) = sources_local_line_ndown_curr(:) + w1*sources_vertex_line_ndown(:,ivts(iv))
        enddo
     endif
  endif
end subroutine sources_find_srcalp_interpol_multi
end module sources_module
