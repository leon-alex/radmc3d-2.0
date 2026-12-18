!=======================================================================
!                 GAS CONTINUUM OPACITY/EMISSION MODULE
!
! In this module various gas continuum opacities and emissivities are
! implemented. Currently we have:
!  
!  - General free-free extinction and emission for a thermal electron 
!    and ion distribution (Gordon & Sorochenko 2002, Kluwer book)
!
! Planned future continua are:
! 
!  - Various bound-free continua, which may be linked to a future 
!    planned ionization module. 
!  - H- opacity (T.L.John 1988, A&A 193, 189-192), consisting of:
!    - Free-free part:                       hnu + e- + H --> H + e- 
!    - Bound-free part (photo-detachment):   hnu + H-     --> H + e-
!  - H2- opacity (W.B.Somerville 1963, ApJ 139, 192), consisting of:
!    - Free-free part:                       hnu + e- + H2 --> H2 + e-
!    - (bound-free is argued to be negligible)
!  - H2+ opacity (Mihalas 1965)
!  - He opacity (Peach 1970)
!  - He- opacity (Carbon, Gingerich & Latham 1969)
!  - H2+H2 and H2+He opacity (Borysov 2002)
! =======================================================================
module gascontinuum_module
  use rtglobal_module
  use ioput_module
  use mathroutines_module
  !
  ! Precomputed frequency factors for fast free-free emission/absorption
  !
  integer :: gascont_precomp_nf = 0
  double precision, allocatable :: gascont_precomp_freq(:)
  double precision, allocatable :: gascont_precomp_fpow(:)
  double precision, allocatable :: gascont_precomp_bpref(:)
  double precision, allocatable :: gascont_precomp_hnu(:)

contains

!------------------------------------------------------------------------
!             PRECOMPUTE FREQUENCY FACTORS FOR FREE-FREE
!------------------------------------------------------------------------
subroutine gascont_prep_freq(nrfreq,freq)
  implicit none
  integer, intent(in) :: nrfreq
  double precision, intent(in) :: freq(nrfreq)
  integer :: inu
  if(allocated(gascont_precomp_freq)) deallocate(gascont_precomp_freq)
  if(allocated(gascont_precomp_fpow)) deallocate(gascont_precomp_fpow)
  if(allocated(gascont_precomp_bpref)) deallocate(gascont_precomp_bpref)
  if(allocated(gascont_precomp_hnu)) deallocate(gascont_precomp_hnu)
  gascont_precomp_nf = nrfreq
  if(nrfreq.le.0) return
  allocate(gascont_precomp_freq(nrfreq),gascont_precomp_fpow(nrfreq), &
           gascont_precomp_bpref(nrfreq),gascont_precomp_hnu(nrfreq))
  do inu=1,nrfreq
     gascont_precomp_freq(inu)  = freq(inu)
     gascont_precomp_fpow(inu)  = freq(inu)**(-2.1d0)
     gascont_precomp_bpref(inu) = 1.47455d-47 * freq(inu) * freq(inu) * freq(inu)
     gascont_precomp_hnu(inu)   = 4.7989d-11 * freq(inu)
  enddo
end subroutine gascont_prep_freq

!------------------------------------------------------------------------
!                        INITIALIZE STUFF
!------------------------------------------------------------------------
subroutine gascont_init(action)
  implicit none
  integer :: action
  !
  ! Action=0 means do nothing, action=1 means read if not yet read,
  ! action=2 means re-read.
  !
  if(action.eq.0) then
     return
  endif
  !
  ! Sanity check
  !
  if(.not.rt_incl_gascont) then
     write(stdo,*) 'ERROR: Cannot initialize gas continuum opacity if rt_incl_gascont.eq..false.'
     stop
  endif
  ! 
  ! If including free-free emission, then read the ion number density and 
  ! electron number if they have not yet been read in. Also make sure the
  ! gas temperature is known
  !
  if(rt_incl_gascont_freefree) then
     call read_gas_temperature(action)
     call read_electron_numberdensity(action)
     call read_ion_numberdensity(action)
  endif
  !
end subroutine gascont_init


!------------------------------------------------------------------------
!                        CLEAN STUFF UP
!------------------------------------------------------------------------
subroutine gascont_cleanup()
  if(allocated(electron_numdens)) deallocate(electron_numdens)
  if(allocated(ion_numdens)) deallocate(ion_numdens)
  if(allocated(gascont_precomp_freq)) deallocate(gascont_precomp_freq)
  if(allocated(gascont_precomp_fpow)) deallocate(gascont_precomp_fpow)
  if(allocated(gascont_precomp_bpref)) deallocate(gascont_precomp_bpref)
  if(allocated(gascont_precomp_hnu)) deallocate(gascont_precomp_hnu)
  gascont_precomp_nf = 0
end subroutine gascont_cleanup


!------------------------------------------------------------------------
!             ADD ALL GAS CONTINUUM SOURCES TO SRC AND ALP         
!------------------------------------------------------------------------
subroutine gascont_addto_jnu_alpnu(index,nrfreq,inu0,inu1,freq,src,alp,precomp_off)
  implicit none
!GCC$ builtin (exp) attributes simd (notinbranch) if('x86_64')
  integer :: nrfreq,inu0,inu1,inu,index,ip_off,ip_k
  integer, optional, intent(in) :: precomp_off
  double precision :: freq(nrfreq),src(nrfreq),alp(nrfreq),dumalpha
  double precision :: ne,ni,tg,pref,invT,xx,bpl,nu
  double precision, parameter :: explargest = 709.78271d0
  logical :: use_precomp
  !
  ! Check if we are indeed in a cell
  !
  if(index.lt.1) return
  !
  ! Switch between various processes
  !
  if(rt_incl_gascont_freefree) then
     !
     ! Include thermal free-free emission.
     !
     if(debug_check_all.eq.1) then
        if(.not.allocated(electron_numdens).or. &
           .not.allocated(ion_numdens).or.&
           .not.allocated(gastemp)) then
           write(stdo,*) 'ERROR: For free-free emission we need electron and ion number densities and gastemp'
           stop
        endif
     endif
     !
     ne = electron_numdens(index)
     if(ne.le.0.d0) return
     ni = ion_numdens(index)
     if(ni.le.0.d0) return
     tg = gastemp(index)
     if(tg.le.0.d0) return
     !
     ! Now implement the free-free formula:
     !   alpha_nu = 0.2120 N_e N_i / nu^2.1 T^1.35
     ! Hoist cell-constant factor outside the frequency loop
     !
     pref = 0.2120d0 * ne * ni * (tg**(-1.35d0))
     invT = 1.d0 / tg
     ip_off = 0
     if(present(precomp_off)) ip_off = precomp_off
     use_precomp = .false.
     if((ip_off + inu1).le.gascont_precomp_nf) then
        if((freq(inu0).eq.gascont_precomp_freq(ip_off+inu0)).and. &
           (freq(inu1).eq.gascont_precomp_freq(ip_off+inu1))) then
           use_precomp = .true.
        endif
     endif
     if(use_precomp) then
        !$OMP SIMD PRIVATE(inu,ip_k,dumalpha,xx,bpl)
        do inu=inu0,inu1
           ip_k     = ip_off + inu
           dumalpha = pref * gascont_precomp_fpow(ip_k)
           alp(inu) = alp(inu) + dumalpha
           xx       = gascont_precomp_hnu(ip_k) * invT
           bpl      = merge(0.d0, &
                            gascont_precomp_bpref(ip_k) / (exp(min(xx, explargest)) - 1.d0) + 1.d-290, &
                            xx.gt.explargest)
           src(inu) = src(inu) + dumalpha * bpl
        enddo
     else
        !$OMP SIMD PRIVATE(inu,nu,dumalpha,xx,bpl)
        do inu=inu0,inu1
           nu       = freq(inu)
           dumalpha = pref * (nu**(-2.1d0))
           alp(inu) = alp(inu) + dumalpha
           xx       = (4.7989d-11 * nu) * invT
           bpl      = merge(0.d0, &
                            (1.47455d-47 * nu * nu * nu) / (exp(min(xx, explargest)) - 1.d0) + 1.d-290, &
                            xx.gt.explargest)
           src(inu) = src(inu) + dumalpha * bpl
        enddo
     endif
     !
  endif
  !
end subroutine gascont_addto_jnu_alpnu

end module gascontinuum_module
