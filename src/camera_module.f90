module camera_module
  use iso_c_binding, only: c_int, c_double, c_char
  use rtglobal_module
  use amrray_module
  use dust_module
  use lines_module
  use gascontinuum_module
  use stars_module
  use montecarlo_module
  use ioput_module
  use userdef_module
  use mathroutines_module
  use sources_module
  use constants_module

  interface
     integer(c_int) function radmc_has_avx2_walkers() bind(C)
        import :: c_int
     end function radmc_has_avx2_walkers

     subroutine radmc_rt2nd_fused2v_avx2( &
          nf, interp_jnu, half_ds, dtau_max_seg, w1, w2, &
          vsnu1, vsnu2, vanu1, vanu2, &
          snu_p, anu_p, jnu_p, snu_c, anu_c, jnu_c, intens) bind(C, name="radmc_rt2nd_fused2v_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nf, interp_jnu
        real(c_double), value :: half_ds, dtau_max_seg, w1, w2
        real(c_double), intent(in)    :: vsnu1(*), vsnu2(*), vanu1(*), vanu2(*)
        real(c_double), intent(in)    :: snu_p(*), anu_p(*), jnu_p(*)
        real(c_double), intent(out)   :: snu_c(*), anu_c(*), jnu_c(*)
        real(c_double), intent(inout) :: intens(*)
     end subroutine radmc_rt2nd_fused2v_avx2

     subroutine radmc_rt2nd_fused4v_avx2( &
          nf, interp_jnu, half_ds, dtau_max_seg, w1, w2, w3, w4, &
          vsnu1, vsnu2, vsnu3, vsnu4, vanu1, vanu2, vanu3, vanu4, &
          snu_p, anu_p, jnu_p, snu_c, anu_c, jnu_c, intens) bind(C, name="radmc_rt2nd_fused4v_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nf, interp_jnu
        real(c_double), value :: half_ds, dtau_max_seg, w1, w2, w3, w4
        real(c_double), intent(in)    :: vsnu1(*), vsnu2(*), vsnu3(*), vsnu4(*)
        real(c_double), intent(in)    :: vanu1(*), vanu2(*), vanu3(*), vanu4(*)
        real(c_double), intent(in)    :: snu_p(*), anu_p(*), jnu_p(*)
        real(c_double), intent(out)   :: snu_c(*), anu_c(*), jnu_c(*)
        real(c_double), intent(inout) :: intens(*)
     end subroutine radmc_rt2nd_fused4v_avx2

     subroutine radmc_rt1st_cached_avx2( &
          nf, ds, xp_max, alp, src, intens) bind(C, name="radmc_rt1st_cached_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nf
        real(c_double), value :: ds, xp_max
        real(c_double), intent(in)    :: alp(*), src(*)
        real(c_double), intent(inout) :: intens(*)
     end subroutine radmc_rt1st_cached_avx2

     integer(c_int) function radmc_cam_trace4_spher2d_avx2( &
          nx, ny, mirror_eq, active_mask, mode, do_celldxmin, &
          refine_thresh, refine_crit, rin2, cav_dx, &
          rsq, th, topq, sph_rc, sph_dumr, sph_tht, sph_thp, alp, src, &
          rx, ry, rz, rdx, rdy, rdz, dxy2, dz2, dsend, intens, celldxmin, &
          taustop, xstop, ystop, zstop, ix, iy, icell, status_out) &
          bind(C, name="radmc_cam_trace4_spher2d_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nx, ny, mirror_eq, active_mask, mode, do_celldxmin
        real(c_double), value :: refine_thresh, refine_crit, rin2, cav_dx
        real(c_double), intent(in)    :: rsq(*), th(*), sph_rc(*), sph_dumr(*), sph_tht(*), sph_thp(*)
        real(c_double), intent(in)    :: alp(*), src(*), rdx(4), rdy(4), dxy2(4), dz2(4)
        integer(c_int), intent(in)    :: topq(*)
        real(c_double), intent(inout) :: rx(4), ry(4), rz(4), rdz(4), dsend(4), intens(*), celldxmin(4)
        real(c_double), intent(inout) :: taustop(4), xstop(4), ystop(4), zstop(4)
        integer(c_int), intent(inout) :: ix(4), iy(4), icell(4)
        integer(c_int), intent(out)   :: status_out(4)
     end function radmc_cam_trace4_spher2d_avx2

     integer(c_int) function radmc_cam_trace4_spher3d_avx2( &
          nx, ny, nz, mirror_eq, cyclic_phi, active_mask, mode, do_celldxmin, &
          refine_thresh, refine_crit, rin2, cav_dx, &
          rsq, th, ph, topq, sph_rc, sph_dumr, sph_tht, sph_thp, alp, src, &
          rx, ry, rz, rdx, rdy, rdz, dxy2, dz2, dsend, intens, celldxmin, &
          taustop, xstop, ystop, zstop, ix, iy, iz, icell, status_out) &
          bind(C, name="radmc_cam_trace4_spher3d_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nx, ny, nz, mirror_eq, cyclic_phi, active_mask, mode, do_celldxmin
        real(c_double), value :: refine_thresh, refine_crit, rin2, cav_dx
        real(c_double), intent(in)    :: rsq(*), th(*), ph(*), sph_rc(*), sph_dumr(*), sph_tht(*), sph_thp(*)
        real(c_double), intent(in)    :: alp(*), src(*), rdx(4), rdy(4), dxy2(4), dz2(4)
        integer(c_int), intent(in)    :: topq(*)
        real(c_double), intent(inout) :: rx(4), ry(4), rz(4), rdz(4), dsend(4), intens(*), celldxmin(4)
        real(c_double), intent(inout) :: taustop(4), xstop(4), ystop(4), zstop(4)
        integer(c_int), intent(inout) :: ix(4), iy(4), iz(4), icell(4)
        integer(c_int), intent(out)   :: status_out(4)
     end function radmc_cam_trace4_spher3d_avx2

     integer(c_int) function radmc_cam_trace4_2nd_spher2d_avx2( &
          nx, ny, mirror_eq, active_mask, interp_jnu, do_celldxmin, &
          maxda_val, refine_thresh, refine_crit, rin2, cav_dx, &
          rsq, th, topq, xi_x, invdxi_x, xi_y, invdxi_y, &
          sph_rc, sph_dumr, sph_tht, sph_thp, vanu, vsnu, &
          rx, ry, rz, rdx, rdy, rdz, dxy2, dz2, dsend, intens, &
          anu_p, snu_p, jnu_p, celldxmin, ix, iy, icell, status_out) &
          bind(C, name="radmc_cam_trace4_2nd_spher2d_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nx, ny, mirror_eq, active_mask, interp_jnu, do_celldxmin
        real(c_double), value :: maxda_val, refine_thresh, refine_crit, rin2, cav_dx
        real(c_double), intent(in)    :: rsq(*), th(*), xi_x(*), invdxi_x(*), xi_y(*), invdxi_y(*)
        real(c_double), intent(in)    :: sph_rc(*), sph_dumr(*), sph_tht(*), sph_thp(*), vanu(*), vsnu(*)
        real(c_double), intent(in)    :: rdx(4), rdy(4), dxy2(4), dz2(4)
        integer(c_int), intent(in)    :: topq(*)
        real(c_double), intent(inout) :: rx(4), ry(4), rz(4), rdz(4), dsend(4), intens(4)
        real(c_double), intent(inout) :: anu_p(4), snu_p(4), jnu_p(4), celldxmin(4)
        integer(c_int), intent(inout) :: ix(4), iy(4), icell(4)
        integer(c_int), intent(out)   :: status_out(4)
     end function radmc_cam_trace4_2nd_spher2d_avx2

     integer(c_int) function radmc_cam_trace4_cart_reg_avx2( &
          nx, ny, nz, active_mask, mode, &
          xgrid, ygrid, zgrid, alp, src, &
          rx, ry, rz, rdx, rdy, rdz, invdx, invdy, invdz, dsend, intens, &
          taustop, xstop, ystop, zstop, ix, iy, iz, icell, status_out) &
          bind(C, name="radmc_cam_trace4_cart_reg_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nx, ny, nz, active_mask, mode
        real(c_double), intent(in)    :: xgrid(*), ygrid(*), zgrid(*), alp(*), src(*)
        real(c_double), intent(in)    :: rdx(4), rdy(4), rdz(4), invdx(4), invdy(4), invdz(4)
        real(c_double), intent(inout) :: rx(4), ry(4), rz(4), dsend(4), intens(*)
        real(c_double), intent(inout) :: taustop(4), xstop(4), ystop(4), zstop(4)
        integer(c_int), intent(inout) :: ix(4), iy(4), iz(4), icell(4)
        integer(c_int), intent(out)   :: status_out(4)
     end function radmc_cam_trace4_cart_reg_avx2

     integer(c_int) function radmc_cam_trace4_cart_amr_avx2( &
          xdim, ydim, zdim, active_mask, mode, do_celldxmin, abort_level, &
          leaf_bounds, leaf_info, node_xc, node_child, alp, src, &
          rx, ry, rz, rdx, rdy, rdz, invdx, invdy, invdz, dsend, intens, deepest_lvl, &
          taustop, xstop, ystop, zstop, icell, status_out) &
          bind(C, name="radmc_cam_trace4_cart_amr_avx2")
        import :: c_int, c_double
        integer(c_int), value :: xdim, ydim, zdim, active_mask, mode, do_celldxmin, abort_level
        real(c_double), intent(in)    :: leaf_bounds(*), node_xc(*), alp(*), src(*)
        integer(c_int), intent(in)    :: leaf_info(*), node_child(*)
        real(c_double), intent(in)    :: rdx(4), rdy(4), rdz(4), invdx(4), invdy(4), invdz(4)
        real(c_double), intent(inout) :: rx(4), ry(4), rz(4), dsend(4), intens(*)
        integer(c_int), intent(inout) :: deepest_lvl(4), icell(4)
        real(c_double), intent(inout) :: taustop(4), xstop(4), ystop(4), zstop(4)
        integer(c_int), intent(out)   :: status_out(4)
     end function radmc_cam_trace4_cart_amr_avx2

     integer(c_int) function radmc_cam_trace4_2nd_cart_amr_avx2( &
          xdim, ydim, zdim, active_mask, interp_jnu, do_celldxmin, abort_level, &
          leaf_bounds, leaf_info, node_xc, node_child, cell_corners, vanu, vsnu, &
          rx, ry, rz, rdx, rdy, rdz, invdx, invdy, invdz, dsend, intens, &
          anu_p, snu_p, jnu_p, deepest_lvl, icell, status_out) &
          bind(C, name="radmc_cam_trace4_2nd_cart_amr_avx2")
        import :: c_int, c_double
        integer(c_int), value :: xdim, ydim, zdim, active_mask, interp_jnu, do_celldxmin, abort_level
        real(c_double), intent(in)    :: leaf_bounds(*), node_xc(*), vanu(*), vsnu(*)
        integer(c_int), intent(in)    :: leaf_info(*), node_child(*), cell_corners(*)
        real(c_double), intent(in)    :: rdx(4), rdy(4), rdz(4), invdx(4), invdy(4), invdz(4)
        real(c_double), intent(inout) :: rx(4), ry(4), rz(4), dsend(4), intens(4)
        real(c_double), intent(inout) :: anu_p(4), snu_p(4), jnu_p(4)
        integer(c_int), intent(inout) :: deepest_lvl(4), icell(4)
        integer(c_int), intent(out)   :: status_out(4)
     end function radmc_cam_trace4_2nd_cart_amr_avx2

     integer(c_int) function radmc_cam_ray_1st_mlam_spher2d_avx2( &
          nx, ny, nf, mirror_eq, do_celldxmin, &
          refine_thresh, refine_crit, rin2, cav_dx, &
          rsq, th, topq, sph_rc, sph_dumr, sph_tht, sph_thp, &
          alp, alpmax, src, &
          rx, ry, rz, rdx, rdy, rdz, dxy2, dz2, dsend, celldxmin, &
          ix, iy, icell, intens) &
          bind(C, name="radmc_cam_ray_1st_mlam_spher2d_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nx, ny, nf, mirror_eq, do_celldxmin
        real(c_double), value :: refine_thresh, refine_crit, rin2, cav_dx
        real(c_double), value :: rdx, rdy, dxy2, dz2
        real(c_double), intent(in)    :: rsq(*), th(*), sph_rc(*), sph_dumr(*), sph_tht(*), sph_thp(*)
        real(c_double), intent(in)    :: alp(*), alpmax(*), src(*)
        integer(c_int), intent(in)    :: topq(*)
        real(c_double), intent(inout) :: rx, ry, rz, rdz, dsend, celldxmin, intens(*)
        integer(c_int), intent(inout) :: ix, iy, icell
     end function radmc_cam_ray_1st_mlam_spher2d_avx2

     integer(c_int) function radmc_cam_ray_2nd_mlam_spher2d_avx2( &
          nx, ny, nf, mirror_eq, interp_jnu, do_celldxmin, no_jnu_when_alp0, &
          maxda_val, refine_thresh, refine_crit, rin2, cav_dx, &
          rsq, th, topq, xi_x, invdxi_x, xi_y, invdxi_y, &
          sph_rc, sph_dumr, sph_tht, sph_thp, &
          vanu, vsnu, vanumax, &
          rx, ry, rz, rdx, rdy, rdz, dxy2, dz2, dsend, celldxmin, &
          anu_prev, snu_prev, jnu_prev, amax_prev, &
          ix, iy, icell, intens) &
          bind(C, name="radmc_cam_ray_2nd_mlam_spher2d_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nx, ny, nf, mirror_eq, interp_jnu, do_celldxmin, no_jnu_when_alp0
        real(c_double), value :: maxda_val, refine_thresh, refine_crit, rin2, cav_dx
        real(c_double), value :: rdx, rdy, dxy2, dz2
        real(c_double), intent(in)    :: rsq(*), th(*), xi_x(*), invdxi_x(*), xi_y(*), invdxi_y(*)
        real(c_double), intent(in)    :: sph_rc(*), sph_dumr(*), sph_tht(*), sph_thp(*)
        real(c_double), intent(in)    :: vanu(*), vsnu(*), vanumax(*)
        integer(c_int), intent(in)    :: topq(*)
        real(c_double), intent(inout) :: rx, ry, rz, rdz, dsend, celldxmin, amax_prev
        real(c_double), intent(inout) :: anu_prev(*), snu_prev(*), jnu_prev(*), intens(*)
        integer(c_int), intent(inout) :: ix, iy, icell
     end function radmc_cam_ray_2nd_mlam_spher2d_avx2

     subroutine radmc_rt2nd_doppcatch_nojump_avx2( &
          nf, half_ds, anu_p, anu_c, jnu_p, jnu_c, &
          ln_anu_p, ln_anu_c, ln_jnu_p, ln_jnu_c, intens) &
          bind(C, name="radmc_rt2nd_doppcatch_nojump_avx2")
        import :: c_int, c_double
        integer(c_int), value :: nf
        real(c_double), value :: half_ds
        real(c_double), intent(in)    :: anu_p(*), anu_c(*), jnu_p(*), jnu_c(*)
        real(c_double), intent(in)    :: ln_anu_p(*), ln_anu_c(*), ln_jnu_p(*), ln_jnu_c(*)
        real(c_double), intent(inout) :: intens(*)
     end subroutine radmc_rt2nd_doppcatch_nojump_avx2

     subroutine radmc_fmt_e21_14_row(nx, donoclip, vals, out) &
          bind(C, name="radmc_fmt_e21_14_row")
        import :: c_int, c_double, c_char
        integer(c_int), value :: nx, donoclip
        real(c_double), intent(in) :: vals(*)
        character(kind=c_char), intent(out) :: out(*)
     end subroutine radmc_fmt_e21_14_row

     subroutine radmc_fmt_e21_14_stokes_row(nx, donoclip, vI, vQ, vU, vV, out) &
          bind(C, name="radmc_fmt_e21_14_stokes_row")
        import :: c_int, c_double, c_char
        integer(c_int), value :: nx, donoclip
        real(c_double), intent(in) :: vI(*), vQ(*), vU(*), vV(*)
        character(kind=c_char), intent(out) :: out(*)
     end subroutine radmc_fmt_e21_14_stokes_row

     subroutine radmc_fmt_e13_6_t3d_row(nx, vx, vy, vz, out) &
          bind(C, name="radmc_fmt_e13_6_t3d_row")
        import :: c_int, c_double, c_char
        integer(c_int), value :: nx
        real(c_double), intent(in) :: vx(*), vy(*), vz(*)
        character(kind=c_char), intent(out) :: out(*)
     end subroutine radmc_fmt_e13_6_t3d_row
  end interface
  !
  ! This module computes images using ray-tracing. There are two modes of
  ! viewing: one with the observer at infinity (good for most astrophysical
  ! purposes) and one with a local observer (good for public relations movies
  ! for instance). 
  !
  ! ----------------------------------------------------------------------------
  !
  ! Main settings
  !
  !   What do we truly transfer?
  !
  !       1 = The actual radiative transfer [default]
  !      -1 = The total column depth is 'traced' along each ray. 
  !      -2 = The total optical depth is 'traced' along each ray.
  !      -3 = The total optical depth is 'traced' along each ray, and
  !           the point is found where tau_tot-tau=1, i.e. where the
  !           optical depth toward the user is 1 at that frequency.
  !
  integer :: camera_tracemode=1
  !
  !   Do we do first-order integration of the transfer equation (=cell
  !   based, i.e. the default) or second order (=corner based, i.e. much
  !   smoother, and for line radiative transfer allows capturing 
  !   Doppler crossings).
  !
  logical :: camera_secondorder=.false.
  !
  !   Do we include the full Stokes vector in the ray-tracing?
  !
  logical :: camera_stokesvector=.false.
  !
  !   If we have very narrow lines (i.e. intrinsic line width smaller
  !   than cell-to-cell doppler shifts), then the ray-tracing may go wrong
  !   if no sub-stepping is done in the transfer equation when the line
  !   doppler-shifts through the frequency-of-sight. With this flag we can
  !   switch on this careful kind of integration of the transfer equation.
  !   This assures that the result of the ray-tracing is correct, even 
  !   in the presence of strong velocity gradients and narrow lines. 
  !
  !   NOTE: This does NOT assure that the pixel size of the image is 
  !         sufficiently small to catch the regions of the image where 
  !         the line is visible. In extreme cases (very narrow line, very
  !         strong velocity gradients) these regions can be very narrow,
  !         and thus easily missed with coarse pixel resolution. An example
  !         of such a case would be a keplerian disk around a massive object,
  !         in which T_disk <<< T_virial. See Pontoppidan et al. 2009. 
  !
  !   NOTE: We use the variable lines_widthmargin from the lines_module
  !         to determine the window around the line center within which
  !         we insist on doing sub-stepping should it become necessary.
  !
  logical :: camera_catch_doppler_line=.false.
  !
  !   For the doppler catching algorithm (see above): How fine velocity
  !   resolution do you wish for the sub-stepping? Also in same units.
  !   Currently set to 0.2, which is more than fine enough. Also here
  !   you may experiment with courser values (try 0.4, for instance).
  !   The default is the safe value.
  !
  double precision :: camera_catch_doppler_resolution=0.2d0
  !
  !   This is the main switch for the perspective of the viewer: if this
  !   variable is false, the observer-at-infinity mode is used. If this is
  !   true, the local-observer mode is used.
  !
  logical :: camera_localobserver=.false.
  integer :: camera_localobs_projection=1
  !
  !   If this integer is set to 1, then the stars are included in the images.
  !   In this version they are only included as point sources.
  !
  integer :: camera_incl_stars
  !
  !   Dump subpixeling diagnostics?
  !
  logical :: camera_diagnostics_subpix=.false.
  !
  ! For camera_tracemode=-3 we must set the camera_taustop=1d99 before
  ! the first trace, and then at the second trace it will stop at
  ! optical depth = camera_taustop, where taustop = tautot-tausurface 
  ! so that we can figure out where that point is.
  !
  double precision :: camera_tausurface=1.d0
  double precision, allocatable :: camera_taustop(:)
  double precision, allocatable :: camera_xstop(:),camera_ystop(:),camera_zstop(:)
  double precision, allocatable :: camera_dstop(:)
  !$OMP THREADPRIVATE(camera_taustop,camera_xstop,camera_ystop,camera_zstop,camera_dstop)
  double precision, allocatable, private :: anu_m(:,:), snu_m(:,:,:), jnu_m(:,:,:)
  double precision, allocatable, private :: ln_anu_m(:,:), ln_jnu_m(:,:)
  integer, allocatable, private :: nsteps_m(:)
  !$OMP THREADPRIVATE(anu_m,snu_m,jnu_m,ln_anu_m,ln_jnu_m,nsteps_m)
  double precision, allocatable :: camera_tausurface_x(:,:,:)
  double precision, allocatable :: camera_tausurface_y(:,:,:)
  double precision, allocatable :: camera_tausurface_z(:,:,:)
  !
  ! Variables and arrays
  !
  !   The camera-local frequency array
  !
  double precision, allocatable :: camera_frequencies(:)
  integer :: camera_nrfreq=0
  !
  !   The point to which the camera points is a 3-D point in space. This
  !   is used in both viewing modes. For the observer-at-infinity mode this
  !   is merely responsible for a shift of the camera pointing such that the
  !   center of the image plane is at the pointing position (but see 
  !   camera_zoomcenter_x/y below), while for the local-observer mode this
  !   position is used relative to the camera_observer_position (see below)
  !   to determine the camera viewing direction.
  !
  double precision :: camera_pointing_position(1:3)
  !
  !   The size of the image, from image center to image boundary. I.e. the
  !   total size (from edge to edge) is twice this value. 
  !
  double precision :: camera_image_halfsize_x
  double precision :: camera_image_halfsize_y
  !
  !   In the image plane you can specify where you center your 'ccd camera'.
  !   For the observer-at-infinity mode you can get a similar effect by
  !   adapting the camera_pointing_position. It can then nevertheless be 
  !   useful for zooming-in, not requiring any 3-D transformations to 
  !   convert a sub-field in an existing image into a new camera_pointing_position.
  !   For the local-observer mode the zoomcenter is in fact not reproducable
  !   with a different pointing position because of spherical aberrations. The
  !   zoomcenter stuff is done in the image plane, i.e. the location of the
  !   'ccd camera' in the focal plane of the 'telescope'.
  !
  double precision :: camera_zoomcenter_x
  double precision :: camera_zoomcenter_y
  !
  !   For local observer mode, if a fisheye projection (for planetarium
  !   dome, OMNIMAX) is chosen, his is the shift between the pointing
  !   direction and the zenith of the projection.
  !
  double precision :: camera_localobs_zenith
  !
  !   The orientation of the camera. The center of the image stays put, but
  !   the pixels of the camera are rotated around this point.
  !
  double precision :: camera_pointing_degr_posang
  double precision :: camera_pointing_cos_posang
  double precision :: camera_pointing_sin_posang
  !
  !   For the local-observer mode: this is the position of the observer.
  !   This has no meaning in the observer-at-infinity mode.
  !
  double precision :: camera_observer_position(1:3)
  !
  !   For the flux-conserving mode of imaging, this is the criterion for how
  !   much each pixel should be refined to assure flux conservation. This is
  !   typically of order 1, with smaller values leading to more accurate images
  !   (i.e. each pixel representing the true flux better), but also requiring
  !   more computational power. This does not have meaning for (future??) 
  !   Monte-Carlo style images.
  !
  double precision :: camera_refine_criterion
  double precision :: camera_spher_cavity_relres=0.05d0
!  double precision :: camera_min_aspectratio=0.05d0
  double precision :: camera_min_drr=0.003d0
  double precision :: camera_max_dangle=0.3d0
  double precision :: camera_min_dangle=0.05d0
  integer :: camera_subpixeling_npixfine,camera_subpixeling_npixtot
  !
  !   The number of pixels in x and y image-plane directions.
  !
  integer :: camera_image_nx,camera_image_ny
  !
  !   The number of pixels in r and phi image-plane directions (for circular images)
  !
  integer :: camera_image_nr,camera_image_nphi
  !
  !   Flags and variables for the setting of the camera_frequencies array
  !
  integer :: camera_theinu,camera_range_nlam
  double precision :: camera_lambdamic,camera_lambdamic1
  logical :: camera_loadcolor
  logical :: camera_loadlambdas
  logical :: camera_setfreq_global
  !
  !   For the flux-conserving capabilities of the ray-traced images this number
  !   gives the maximum number of times a pixel is allowed to recursively split
  !   into 2x2 sub-pixels. If this number is set to 0, then the ray-traced images
  !   are one-ray-per-pixel: this means that details in the model that are on
  !   scales smaller than the pixel can resolve may be missed entrely, and may
  !   lead to under-estimation of the flux, or if a very bright un-resolved 
  !   detail is hit by coincidence it may lead to over-estimation of the flux
  !   in this pixel. The flux-conserving scheme to avoid this is to recursively
  !   refine the pixel into sub-pixels and once the required resolution is
  !   achieved, add all contributions up (weighted by their sub-pixel size)
  !   to get the 'true' flux of the pixel which is then converted into an
  !   average intensity of the pixel.
  !
  integer :: camera_nrrefine 
  !
  !   For the observer-at-infinity mode these represent the angular position
  !   of the observer at infinity in units of degrees. If theta=0, then the
  !   observer views the stuff from the top (x=y=0, z=infinity). If theta=
  !   pi the observer views from the bottom (x=y=0, z=-infinity). If theta=
  !   pi/2 then the viewer is in the z=0 plane. Other values are obvious from
  !   these specifications. For values of 0<theta<pi the value of phi determines
  !   the location in the remaining degree of freedom. Example: if theta=pi/2
  !   and phi=0 then the observer is located at y=-infinity, x=0, z=0. If theta=pi/2
  !   and phi=pi/2 the observer is x=-infinity, y=0, z=0. 
  !
  double precision :: camera_observer_degr_theta=0.d0
  double precision :: camera_observer_degr_phi=0.d0
  !
  !   Precalculated cosine and sine of the above variables.
  !
  double precision :: camera_observer_cos_theta=0.d0
  double precision :: camera_observer_cos_phi=0.d0
  double precision :: camera_observer_sin_theta=0.d0
  double precision :: camera_observer_sin_phi=0.d0
  !
  !   The spectrum 
  !
  double precision, allocatable :: camera_spectrum_iquv(:,:)
  !
  !   Flag for use or no use of the aperture option for spectra
  ! 
  logical :: camera_use_aperture_info=.false.
  double precision :: camera_observer_distance_pc=0.d0
  integer :: camera_aperture_nf=0
  double precision, allocatable :: camera_aperture_freq(:)
  double precision, allocatable :: camera_aperture_radius_collectarea(:)
  !
  !   For multiple image vantages (optional). This is useful for making
  !   movies where the observer is changing position. Once can then simply
  !   load these positions into these arrays and do all the image rendering
  !   at once.
  !
  double precision, allocatable :: cameras_pt_pos(:,:)
  double precision, allocatable :: cameras_img_hs_x(:),cameras_img_hs_y(:)
  double precision, allocatable :: cameras_zmc_x(:),cameras_zmc_y(:)
  double precision, allocatable :: cameras_pt_degr_pa(:)
  double precision, allocatable :: cameras_obs_pos(:,:)
  double precision, allocatable :: cameras_obs_degr_th(:)
  double precision, allocatable :: cameras_obs_degr_ph(:)
  integer :: cameras_nr_images=0
  !
  !    Some arrays for the images and for rendering
  !
  double precision, allocatable :: camera_intensity_iquv(:,:)
  double precision, allocatable :: camera_rect_image_iquv(:,:,:,:)
  double precision, allocatable :: camera_circ_image_iquv(:,:,:,:)
  logical :: camera_warn_resolution
  !
  !    Flag to force RADMC-3D to precompute the source function for all frequencies
  !    of the camera_frequencies array at once.
  !
  logical :: camera_scatsrc_allfreq=.false.
  !
  !    Integer specifying if we are/were in a star sphere, and if yes,
  !    which one.
  !
  integer :: camera_istar=0
  !
  !    With how many pixels (in each direction) do we need to resolve the
  !    star(s) if we treat them as spheres?
  !
  double precision :: camera_starsphere_nrpix = 20
  !
  ! The data for the circular images
  !
  integer :: cim_nr,cim_np
  double precision, allocatable :: cim_rc(:),cim_ri(:),cim_pc(:),cim_pi(:)
  double precision, allocatable :: cim_surfarea(:,:)
  integer :: camera_circ_nrphiinf = 128
  integer :: camera_circ_nrext    = 10
  integer :: camera_circ_dbdr     = 1
  integer :: camera_circ_imethod  = 1
  integer :: camera_circ_nrref    = 1
  !
  !    A new mode for scattering images: the lambda single scattering mode. Default
  !    is 0 (i.e. normal Monte Carlo scattering). If set to 1, then use the
  !    do_lambda_starlight_single_scattering() routine instead of do_monte_carlo_scattering().
  !    
  integer :: camera_lambda_starlight_single_scat_mode = 0
  !
  ! For convenience (in particular when using aligned grains): the 
  ! line-of-sight direction vector and the polarization orientation vector
  !
  double precision :: camera_dir(1:3),camera_svec(1:3)
  !
  ! For 2-D axisymmetric models it might be important to limit the 
  ! length of a ray segment to avoid too large changes of the phi
  ! (azimuthal) angle of the ray between two cellwall crossings.
  !
  double precision :: camera_maxdphi = 0.d0
  !
  ! Precomputed image-constant ray geometry for observer-at-infinity fast path
  !
  logical :: cam_ray_precomp_valid = .false.
  double precision :: cam_ray_shift = 0.d0
  double precision :: cam_ray_orig(1:3) = 0.d0
  double precision :: cam_ray_ux(1:3) = 0.d0
  double precision :: cam_ray_uy(1:3) = 0.d0
  double precision :: cam_ray_dir0(1:3) = 0.d0
  double precision :: cam_ray_svec0(1:3) = 0.d0
  !
  ! Precomputed 2D spherical celldxmin tables for 4-ray AVX2 camera fast path
  !
  double precision, allocatable :: cam_sph_rc(:), cam_sph_dumr(:)
  double precision, allocatable :: cam_sph_tht(:), cam_sph_thp(:)
  integer(c_int), allocatable :: cam_sph_topq(:)
  !
  ! Fast lock-free scientific formatter tables for ASCII image/tausurface output
  !
  character(len=2), parameter :: cam_dig2(0:99) = [ &
     '00','01','02','03','04','05','06','07','08','09', &
     '10','11','12','13','14','15','16','17','18','19', &
     '20','21','22','23','24','25','26','27','28','29', &
     '30','31','32','33','34','35','36','37','38','39', &
     '40','41','42','43','44','45','46','47','48','49', &
     '50','51','52','53','54','55','56','57','58','59', &
     '60','61','62','63','64','65','66','67','68','69', &
     '70','71','72','73','74','75','76','77','78','79', &
     '80','81','82','83','84','85','86','87','88','89', &
     '90','91','92','93','94','95','96','97','98','99' ]
  double precision :: cam_pow10_tab(-105:105)
  logical :: cam_pow10_init = .false.
  !
  ! Breadth-first parallel sub-pixel refinement level storage
  !
  type :: cam_ref_level_t
     integer :: n = 0
     integer, allocatable :: parent(:)
     double precision, allocatable :: px(:), py(:)
     double precision, allocatable :: val(:,:,:)
     logical, allocatable :: split(:)
  end type cam_ref_level_t
  !
contains


!-------------------------------------------------------------------------
!                   INITIALIZE THE CAMERA MODULE
!-------------------------------------------------------------------------
subroutine camera_init()
  use amr_module
  implicit none
  integer :: ierr,inu,ispec
  double precision :: temp
  !
  ! Currently the polarization module is not compatible with mirror
  ! symmetry mode in spherical coordinates. 
  !
  if((scattering_mode.ge.4).and.amrray_mirror_equator) then
     write(stdo,*) 'ERROR: Currently polarization is not compatible with'
     write(stdo,*) '       equatorial mirror symmetry mode. This means that'
     write(stdo,*) '       your theta-grid must not only cover the upper'
     write(stdo,*) '       quadrant (0<theta<=pi/2) but both the upper'
     write(stdo,*) '       and the lower quadrant (0<theta<pi).'
     stop
  endif
  !
  ! Currently the aligned grains mode is not compatible with mirror
  ! symmetry mode in spherical coordinates. 
  !
  if((alignment_mode.ne.0).and.amrray_mirror_equator) then
     write(stdo,*) 'ERROR: Currently polarization is not compatible with'
     write(stdo,*) '       equatorial mirror symmetry mode. This means that'
     write(stdo,*) '       your theta-grid must not only cover the upper'
     write(stdo,*) '       quadrant (0<theta<=pi/2) but both the upper'
     write(stdo,*) '       and the lower quadrant (0<theta<pi).'
     stop
  endif
  !
  ! Currently the small angle scattering mode (including polarization) is
  ! not compatible with 2-D spherical coordinates.
  !
  if((scattering_mode.ge.2).and.(igrid_coord.ge.100).and. &
     (amr_dim.eq.1)) then
     write(stdo,*) 'ERROR: Non-isotropic scattering is incompatible with'
     write(stdo,*) '       1-D spherical coordinates.'
     stop
  endif
  !
  ! If you wish to use the doppler-catching of lines, then we must be in second-order mode.
  !
  if(camera_catch_doppler_line) then
     camera_secondorder = .true.
  endif
  !
  ! If you wish to use second order with lines in spherical coordinates, then 
  ! you must have full 3-D spherical coordinates
  !
  if((rt_incl_lines).and.(camera_secondorder).and. &
       (igrid_coord.ge.100).and.(amr_dim.ne.3)) then
     write(stdo,*) 'ERROR: Line radiative transfer with second order'
     write(stdo,*) '       integration is incompatible with'
     write(stdo,*) '       2-D spherical coordinates. Use 3-D spherical '
     write(stdo,*) '       coordinates instead (i.e. include, say, 64 or'
     write(stdo,*) '       more cells in phi-direction).'
     stop
  endif
  !
  ! Aligned grains are incompatible with second order integration 
  !
  if((alignment_mode.ne.0).and.(camera_secondorder)) then
     write(stdo,*) 'ERROR: Grain alignment is incompatible with second order integration.'
     stop
  endif
  !
  ! Aligned grains are incompatible with gas lines
  !
  if((alignment_mode.ne.0).and.(rt_incl_lines)) then
     write(stdo,*) 'ERROR: Grain alignment is incompatible with gas lines.'
     stop
  endif
  !
  ! Aligned grains require full Stokes
  !
  if((alignment_mode.ne.0).and.(.not.camera_stokesvector)) then
     write(stdo,*) 'ERROR: Grain alignment requires full Stokes vector mode.'
     stop
  endif
  !
  ! Aligned grains (for now) only guaranteed to work if 
  ! scattering_mode.ge.4, which automatically includes
  ! the full Stokes vectors in the Monte Carlo module.
  ! Maybe I will later do some checks if it can also
  ! work if MC does not use the full Stokes, but that
  ! is not so urgent.
  !
  if((alignment_mode.ne.0).and.(scattering_mode.lt.4)) then
     write(stdo,*) 'ERROR: Grain alignment requires (at least for now) scattering_mode >= 4.'
     stop
  endif
  !
  ! For now, alignment does not yet work with 2-D axisymmetric
  ! models
  !
  if((alignment_mode.ne.0).and.(igrid_coord.ge.100).and.(amr_dim.ne.3)) then
     write(stdo,*) 'ERROR: Grain alignment does not yet work in 2-D axisymmetry.'
     stop
  endif
  !
  ! Check that the camera frequency array or choice of frequencies from the
  ! global frequency array is made.
  !
  if((camera_nrfreq.le.0).or.(.not.allocated(camera_frequencies))) then
     write(stdo,*) 'ERROR in camera module: cannot init camera if '
     write(stdo,*) '      the camera_frequencies(:) array is not set.'
     stop
  endif
  !
  ! If already initialized before, deallocate some stuff
  !
  call camera_partial_cleanup()
  !
  ! Check some stuff
  !
  if((camera_image_nx.le.0).or.(camera_image_ny.le.0)) then 
     if((camera_image_nr.le.0).or.(camera_image_nphi.le.0)) then
        write(stdo,*) 'ERROR in camera module: Zero number of pixels...'
        stop
     endif
  endif
  if(rt_incl_dust) then
     if(.not.allocated(dust_kappa_abs)) then
        write(stdo,*) 'ERROR in camera module: dust opacities not yet set.'
        stop
     endif
     if(.not.allocated(dustdens)) then
        write(stdo,*) 'ERROR in camera module: dust density array not yet allocated.'
        stop
     endif
     if(.not.allocated(dusttemp)) then
        write(stdo,*) 'ERROR in camera module: dust temperature array not yet allocated.'
        stop
     endif
  else
     if(scattering_mode.ne.0) then
        write(stdo,*) 'ERROR in camera module: if dust not included, cannot have scattering_mode.ne.0.'
        stop
     endif
  endif
  if(rt_incl_lines) then
     if(.not.allocated(lines_aud)) then
        write(stdo,*) 'ERROR in camera module: lines included, but no line data read.'
        stop
     endif
     !
     ! ************ DO MORE CHECKS **************
     !
  endif
  !
  ! Call the sources module initialization
  ! 
  call sources_init(camera_nrfreq,camera_frequencies,camera_secondorder,camera_catch_doppler_line)
  !
  ! Now allocate further arrays
  !
  allocate(camera_spectrum_iquv(1:camera_nrfreq,1:4),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR in camera module: Could not allocate spectrum array.'
     stop
  endif
  allocate(camera_intensity_iquv(1:camera_nrfreq,1:4),STAT=ierr)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR in camera module: Could not allocate camera_intensity_iquv() array'
     stop
  endif
  !
  ! Now allocate the image array for the rectangular images
  !
  if((camera_image_nx.ge.1).and.(camera_image_ny.ge.1)) then
     allocate(camera_rect_image_iquv(1:camera_image_nx,1:camera_image_ny,1:camera_nrfreq,1:4),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in camera module: Could not allocate camera_rect_image_iquv() array'
        stop
     endif
     camera_rect_image_iquv(:,:,:,:) = 0.d0
  endif
  !
  ! Now allocate the image array for the circular images
  !
  if((camera_image_nr.ge.1).and.(camera_image_nphi.ge.1)) then
     allocate(camera_circ_image_iquv(0:camera_image_nr,1:camera_image_nphi,1:camera_nrfreq,1:4),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in camera module: Could not allocate camera_circ_image_iquv() array'
        stop
     endif
     camera_circ_image_iquv(:,:,:,:) = 0.d0
  endif
  !
  ! Some further comments:
  !
  ! If using second order integration in spherical coordinates, then
  ! better set the camera_maxdphi to a reasonably small value.
  !
  if((igrid_coord.ge.100).and.(igrid_coord.lt.200).and.camera_secondorder) then
     if(camera_maxdphi.eq.0d0) then
        write(stdo,*) 'WARNING: camera_maxdphi set to 0. Could be dangerous. Better set it to e.g. 0.1.'
     elseif(camera_maxdphi.le.0.01d0) then
        write(stdo,*) 'WARNING: camera_maxdphi set to very small value >0. ',&
             'This is OK, but it may make the code slow.'
     endif
  endif
  !
end subroutine camera_init



!-------------------------------------------------------------------------
!                     FINALIZE THE CAMERA MODULE
!-------------------------------------------------------------------------
subroutine camera_cleanup()
  implicit none
  !
  ! Clean up the private arrays
  !
  call camera_partial_cleanup()
  !
  ! Clean up all the rest. These are the arrays that may have 
  ! to be set by the user or elsewhere in the program.
  !
  ! ...The wavelength specification arrays
  !
  if(allocated(camera_frequencies)) deallocate(camera_frequencies)
  camera_nrfreq = 0
  !
  ! ...The movie-related arrays
  ! 
  if(allocated(cameras_pt_pos)) deallocate(cameras_pt_pos)
  if(allocated(cameras_img_hs_x)) deallocate(cameras_img_hs_x)
  if(allocated(cameras_img_hs_y)) deallocate(cameras_img_hs_y)
  if(allocated(cameras_zmc_x)) deallocate(cameras_zmc_x)
  if(allocated(cameras_zmc_y)) deallocate(cameras_zmc_y)
  if(allocated(cameras_pt_degr_pa)) deallocate(cameras_pt_degr_pa)
  if(allocated(cameras_obs_pos)) deallocate(cameras_obs_pos)
  if(allocated(cameras_obs_degr_th)) deallocate(cameras_obs_degr_th)
  if(allocated(cameras_obs_degr_ph)) deallocate(cameras_obs_degr_ph)
  !
  ! ...The aperture-related arrays
  !
  if(allocated(camera_aperture_freq)) deallocate(camera_aperture_freq)
  if(allocated(camera_aperture_radius_collectarea)) deallocate(camera_aperture_radius_collectarea)
  !
  ! ...Any circular image stuff
  !
  if(allocated(cim_rc)) deallocate(cim_rc)
  if(allocated(cim_ri)) deallocate(cim_ri)
  if(allocated(cim_pc)) deallocate(cim_pc)
  if(allocated(cim_pi)) deallocate(cim_pi)
  if(allocated(cim_surfarea)) deallocate(cim_surfarea)
  !
end subroutine camera_cleanup


!-------------------------------------------------------------------------
!               RESET THE CAMERA MODULE FOR NEXT ACTION
!
! Here we only clean up the arrays that contain temporary information
! and the arrays that contain results. All these arrays can be deleted
! at the start of a new action without loss of important information.
!-------------------------------------------------------------------------
subroutine camera_partial_cleanup()
  implicit none
  call sources_partial_cleanup()
  if(allocated(camera_rect_image_iquv)) deallocate(camera_rect_image_iquv)
  if(allocated(camera_circ_image_iquv)) deallocate(camera_circ_image_iquv)
  if(allocated(camera_spectrum_iquv)) deallocate(camera_spectrum_iquv)
  if(allocated(camera_intensity_iquv)) deallocate(camera_intensity_iquv)
  !$OMP PARALLEL
  if(allocated(camera_xstop)) deallocate(camera_xstop)
  if(allocated(camera_ystop)) deallocate(camera_ystop)
  if(allocated(camera_zstop)) deallocate(camera_zstop)
  if(allocated(camera_dstop)) deallocate(camera_dstop)
  if(allocated(camera_taustop)) deallocate(camera_taustop)
  if(allocated(anu_m)) deallocate(anu_m)
  if(allocated(snu_m)) deallocate(snu_m)
  if(allocated(jnu_m)) deallocate(jnu_m)
  if(allocated(ln_anu_m)) deallocate(ln_anu_m)
  if(allocated(ln_jnu_m)) deallocate(ln_jnu_m)
  if(allocated(nsteps_m)) deallocate(nsteps_m)
  !$OMP END PARALLEL
  if(allocated(camera_tausurface_x)) deallocate(camera_tausurface_x)
  if(allocated(camera_tausurface_y)) deallocate(camera_tausurface_y)
  if(allocated(camera_tausurface_z)) deallocate(camera_tausurface_z)
end subroutine camera_partial_cleanup


!-------------------------------------------------------------------------
!        PRECOMPUTE IMAGE-CONSTANT RAY BASIS FOR FAST CAMERA_SET_RAY
!-------------------------------------------------------------------------
subroutine camera_prep_ray_constants()
  implicit none
  double precision :: shift,xbk,ybk,zbk,x,y,z,dt_s,thc_s,dumm_s
  integer :: i_s,j_s
  cam_ray_precomp_valid = .false.
  !
  ! Precompute 2D spherical celldxmin tables for 4-ray AVX2 fast path
  !
  if(allocated(cam_sph_rc))   deallocate(cam_sph_rc)
  if(allocated(cam_sph_dumr)) deallocate(cam_sph_dumr)
  if(allocated(cam_sph_tht))  deallocate(cam_sph_tht)
  if(allocated(cam_sph_thp))  deallocate(cam_sph_thp)
  if(allocated(cam_sph_topq)) deallocate(cam_sph_topq)
  if((igrid_type.lt.100).and.(igrid_coord.ge.100).and.(igrid_coord.lt.200).and. &
     (.not.amr_tree_present).and.(amr_ydim.ne.0).and.                          &
     allocated(amrray_finegrid_topquad)) then
     allocate(cam_sph_rc(1:amr_grid_nx), cam_sph_dumr(1:amr_grid_nx))
     allocate(cam_sph_tht(1:amr_grid_ny), cam_sph_thp(1:amr_grid_ny))
     allocate(cam_sph_topq(1:amr_grid_ny))
     do i_s=1,amr_grid_nx
        cam_sph_rc(i_s)   = amr_finegrid_xc(i_s,1,0)
        cam_sph_dumr(i_s) = max(amr_finegrid_xi(i_s+1,1,0) - amr_finegrid_xi(i_s,1,0), &
                                cam_sph_rc(i_s) * camera_min_drr)
     enddo
     do j_s=1,amr_grid_ny
        dt_s = amr_finegrid_xi(j_s+1,2,0) - amr_finegrid_xi(j_s,2,0)
        cam_sph_tht(j_s)  = max(min(dt_s, camera_max_dangle), camera_min_dangle)
        cam_sph_topq(j_s) = merge(1_c_int, 0_c_int, amrray_finegrid_topquad(j_s,0))
        thc_s = amr_finegrid_xc(j_s,2,0)
        if(thc_s.lt.1.d0) then
           dumm_s = thc_s
        elseif(pi-thc_s.lt.1.d0) then
           dumm_s = pi - thc_s
        else
           dumm_s = 1.d0
        endif
        cam_sph_thp(j_s) = max(min(dumm_s * abs(dt_s), camera_max_dangle), camera_min_dangle)
     enddo
  endif
  if(camera_localobserver) return
  !
  shift = sqrt( camera_pointing_position(1)**2 + &
                camera_pointing_position(2)**2 + &
                camera_pointing_position(3)**2 )
  if(star_maxexterndist.gt.0.d0) then
     shift = shift + 2*star_maxexterndist
  endif
  if(igrid_type.lt.100) then
     if(igrid_coord.lt.100) then
        if(igrid_coord.eq.10) then
           if(camera_observer_cos_theta.eq.0.d0) then
              write(stdo,*) 'ERROR: In plane-parallel grid you cannot choose'
              write(stdo,*) '       cos(theta)=0 for the camera.'
              stop
           endif
           shift = shift + sqrt(3.d0)*max(abs(amr_grid_xi(1,3)),&
                            abs(amr_grid_xi(amr_grid_nz+1,3)))/ &
                            abs(camera_observer_cos_theta)
        elseif(igrid_coord.eq.20) then
           if(camera_observer_cos_theta.eq.0.d0) then
              write(stdo,*) 'ERROR: In pencil-parallel grid you cannot choose'
              write(stdo,*) '       cos(theta)=0 for the camera.'
              stop
           endif
           shift = shift + sqrt(3.d0)*max(abs(amr_grid_xi(1,2)),&
                            abs(amr_grid_xi(amr_grid_ny+1,2)),  &
                            abs(amr_grid_xi(1,3)),              &
                            abs(amr_grid_xi(amr_grid_nz+1,3)))/ &
                            abs(camera_observer_cos_theta)
        else
           shift = shift + sqrt(3.d0)*max(abs(amr_grid_xi(1,1)),&
                                       abs(amr_grid_xi(amr_grid_nx+1,1)),&
                                       abs(amr_grid_xi(1,2)),&
                                       abs(amr_grid_xi(amr_grid_ny+1,2)),&
                                       abs(amr_grid_xi(1,3)),&
                                       abs(amr_grid_xi(amr_grid_nz+1,3)))
        endif
     elseif(igrid_coord.lt.200) then
        shift = shift + amr_grid_xi(amr_grid_nx+1,1)
     else
        stop 612
     endif
  else
     write(stdo,*) 'ERROR in camera module: non-regular grids not yet ready'
     stop
  endif
  cam_ray_shift = shift * 3.d0
  !
  ! Direction vector: rotate (0,0,1)
  !
  x = 0.d0; y = 0.d0; z = 1.d0
  ybk = y; zbk = z
  y = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
  z = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
  xbk = x; ybk = y
  x = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
  y =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
  if(abs(x**2+y**2+z**2-1.d0).gt.1d-6) then
     write(stdo,*) 'ERROR in camera module: direction vector not OK.'
     write(stdo,*) x,y,z
     stop
  endif
  cam_ray_dir0(1) = x; cam_ray_dir0(2) = y; cam_ray_dir0(3) = z
  !
  ! Image x-basis vector: rotate (1,0,0)
  !
  x = camera_pointing_cos_posang
  y =-camera_pointing_sin_posang
  z = 0.d0
  ybk = y; zbk = z
  y = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
  z = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
  xbk = x; ybk = y
  x = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
  y =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
  cam_ray_ux(1) = x; cam_ray_ux(2) = y; cam_ray_ux(3) = z
  !
  ! Image y-basis vector (= S-vector): rotate (0,1,0)
  !
  x = camera_pointing_sin_posang
  y = camera_pointing_cos_posang
  z = 0.d0
  ybk = y; zbk = z
  y = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
  z = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
  xbk = x; ybk = y
  x = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
  y =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
  if(abs(x**2+y**2+z**2-1.d0).gt.1d-6) then
     write(stdo,*) 'ERROR in camera module: S-vector not OK.'
     write(stdo,*) x,y,z
     stop
  endif
  cam_ray_uy(1) = x; cam_ray_uy(2) = y; cam_ray_uy(3) = z
  cam_ray_svec0(1) = x; cam_ray_svec0(2) = y; cam_ray_svec0(3) = z
  !
  ! Shifted ray origin for (px=0, py=0)
  !
  cam_ray_orig(1) = camera_pointing_position(1) - cam_ray_shift * cam_ray_dir0(1)
  cam_ray_orig(2) = camera_pointing_position(2) - cam_ray_shift * cam_ray_dir0(2)
  cam_ray_orig(3) = camera_pointing_position(3) - cam_ray_shift * cam_ray_dir0(3)
  cam_ray_precomp_valid = .true.
end subroutine camera_prep_ray_constants


!-------------------------------------------------------------------------
!   4-RAY AVX2 CACHED SINGLE-WAVELENGTH PIXEL-PACKET RAY-TRACER
!   Traces 4 neighboring rays simultaneously (2D spherical, regular 3D
!   Cartesian, or flat 3D Cartesian AMR) for 1st-order RT or tausurf.
!-------------------------------------------------------------------------
subroutine camera_trace4_quad_cached(cam4_mode, nst_in, px4, py4, rt_mode, need_dx, sub_thresh, &
                                     abort_level, init_val, lane_mask_in, taustop4,             &
                                     val4_st, cdx4, xstop4, ystop4, zstop4, dstop4)
  implicit none
  integer, intent(in) :: cam4_mode, nst_in, rt_mode, abort_level, lane_mask_in
  logical, intent(in) :: need_dx
  double precision, intent(in)    :: px4(4), py4(4), sub_thresh, init_val
  double precision, intent(inout) :: taustop4(4)
  double precision, intent(out)   :: val4_st(4,4), cdx4(4), xstop4(4), ystop4(4), zstop4(4), dstop4(4)
  !
  real(c_double) :: rx4(4), ry4(4), rz4(4), rdx4(4), rdy4(4), rdz4(4)
  real(c_double) :: dxy2_4(4), dz2_4(4), invdx4(4), invdy4(4), invdz4(4)
  real(c_double) :: dsend4(4), v1_4(4), anu_p4(4), snu_p4(4), jnu_p4(4), dummy_d(1)
  integer(c_int) :: ix4(4), iy4(4), iz4(4), icell4(4), deep_lvl(4), status_out(4)
  integer(c_int) :: active_mask, ev_mask, mirror_i, cyclic_i, do_cdx_i, ijnu_i, c_mode, dummy_i(1)
  integer :: k, bit_k, ixx, iyy, izz, idx_n, lev_n, ic_old
  double precision :: r_l, th_l, ph_l, ds_v, proj_l, az_l, dumt_l, dump_l, maxda_v
  double precision :: dotp_l, bx_l, by_l, bz_l, rin2, cav_dx, dx_base_l
  double precision :: xp, ex_v, ex1_v, dtau1, dummy2, epstau, px_old, py_old, pz_old
  double precision :: xbk, ybk, zbk, spy, spz, snu_v(4), anu_v, ac_s, sc_s, jc_s
  double precision :: half_ds_s, tmax_s, e0_s, e1_s, ax_s, bx_s, qdr_s
  logical :: arr_v, is_sph_m
  type(amr_branch), pointer :: a_ptr
  !
  val4_st(1,1:4)   = init_val
  val4_st(2:4,1:4) = 0.d0
  v1_4(1:4)        = init_val
  anu_p4(1:4)      = 0.d0
  snu_p4(1:4)      = 0.d0
  jnu_p4(1:4)      = 0.d0
  cdx4(1:4)     = 1.d99
  xstop4(1:4)   = -1.d91
  ystop4(1:4)   = -1.d91
  zstop4(1:4)   = -1.d91
  dstop4(1:4)   = -1.d91
  deep_lvl(1:4) = 0_c_int
  ix4(1:4)      = 1_c_int
  iy4(1:4)      = 1_c_int
  iz4(1:4)      = 1_c_int
  icell4(1:4)   = 0_c_int
  rx4(1:4)      = 0.d0; ry4(1:4) = 0.d0; rz4(1:4) = 0.d0
  rdx4(1:4)     = 0.d0; rdy4(1:4) = 0.d0; rdz4(1:4) = 1.d0
  dxy2_4(1:4)   = 0.d0; dz2_4(1:4) = 1.d0
  invdx4(1:4)   = 0.d0; invdy4(1:4) = 0.d0; invdz4(1:4) = 1.d0
  dsend4(1:4)   = 1.d99
  dummy_d(1)    = 0.d0
  dummy_i(1)    = 0_c_int
  active_mask   = 0_c_int
  rin2          = 0.d0
  cav_dx        = 1.d99
  dx_base_l     = 0.d0
  is_sph_m      = (cam4_mode.eq.1) .or. (cam4_mode.eq.4) .or. (cam4_mode.eq.11)
  if(is_sph_m) then
     rin2   = amr_grid_xi(1,1)**2
     cav_dx = camera_spher_cavity_relres * amr_grid_xi(1,1)
  else
     dx_base_l = amr_grid_xi(2,1) - amr_grid_xi(1,1)
  endif
  !
  ! Initialize each requested lane and advance through initial vacuum into grid
  !
  do k=1,4
     bit_k = ishft(1, k-1)
     if(iand(lane_mask_in, bit_k).eq.0) cycle
     call camera_set_ray(px4(k), py4(k), rx4(k), ry4(k), rz4(k), &
                         rdx4(k), rdy4(k), rdz4(k), dsend4(k))
     if(amrray_mirror_equator) then
        if(rz4(k).eq.0.d0) then
           rdz4(k) = abs(rdz4(k))
        elseif(rz4(k).lt.0.d0) then
           rz4(k)  = -rz4(k)
           rdz4(k) = -rdz4(k)
        endif
     endif
     if(is_sph_m) then
        dxy2_4(k) = rdx4(k)*rdx4(k) + rdy4(k)*rdy4(k)
        dz2_4(k)  = rdz4(k)*rdz4(k)
        call amr_xyz_to_rthphi(rx4(k), ry4(k), rz4(k), r_l, th_l, ph_l)
        call amr_findbasecell(r_l, th_l, ph_l, ixx, iyy, izz)
        if(ixx.gt.0) then
           if(cam4_mode.eq.4) then
              icell4(k) = int(ixx + ((iyy - 1) + (izz - 1)*amr_grid_ny)*amr_grid_nx, c_int)
              iz4(k)    = int(izz, c_int)
           else
              icell4(k) = int(ixx + (iyy - 1)*amr_grid_nx, c_int)
           endif
           ix4(k)      = int(ixx, c_int)
           iy4(k)      = int(iyy, c_int)
           active_mask = ior(active_mask, int(bit_k, c_int))
        else
           idx_n = 0; arr_v = .false.
           do while((.not.arr_v).and.(idx_n.eq.0))
              amrray_ix_curr = -1; amrray_iy_curr = -1; amrray_iz_curr = -1
              call amrray_find_next_location_spher(dsend4(k), rx4(k), ry4(k), rz4(k), &
                   rdx4(k), rdy4(k), rdz4(k), 0, idx_n, ds_v, arr_v)
              dsend4(k) = dsend4(k) - ds_v
              if(need_dx) then
                 if(idx_n.gt.0) then
                    ixx = amrray_ix_next; iyy = amrray_iy_next; izz = amrray_iz_next
                    if(ixx.le.0) call amr_regular_get_ixyz(idx_n, ixx, iyy, izz)
                    r_l    = sqrt(rx4(k)**2 + ry4(k)**2 + rz4(k)**2)
                    proj_l = abs(rdx4(k)*rx4(k) + rdy4(k)*ry4(k) + rdz4(k)*rz4(k)) / r_l
                    az_l   = abs(rdz4(k))
                    dumt_l = cam_sph_rc(ixx) * cam_sph_tht(iyy)
                    dump_l = cam_sph_rc(ixx) * cam_sph_thp(iyy)
                    cdx4(k) = min(cdx4(k), max(cam_sph_dumr(ixx), &
                         min(dumt_l, dump_l, (az_l*dumt_l + (1.d0-az_l)*dump_l)*proj_l)))
                 else
                    dotp_l = rdx4(k)*rx4(k) + rdy4(k)*ry4(k) + rdz4(k)*rz4(k)
                    bx_l = rx4(k) - dotp_l*rdx4(k)
                    by_l = ry4(k) - dotp_l*rdy4(k)
                    bz_l = rz4(k) - dotp_l*rdz4(k)
                    if(bx_l**2 + by_l**2 + bz_l**2 .le. rin2) cdx4(k) = min(cdx4(k), cav_dx)
                 endif
                 if((sub_thresh.gt.0.d0).and.(sub_thresh.gt.cdx4(k)*camera_refine_criterion)) then
                    arr_v = .true.; idx_n = 0; exit
                 endif
              endif
           enddo
           if((.not.arr_v).and.(idx_n.gt.0)) then
              ixx = amrray_ix_next; iyy = amrray_iy_next; izz = amrray_iz_next
              if(ixx.le.0) call amr_regular_get_ixyz(idx_n, ixx, iyy, izz)
              icell4(k)   = int(idx_n, c_int)
              ix4(k)      = int(ixx, c_int)
              iy4(k)      = int(iyy, c_int)
              if(cam4_mode.eq.4) iz4(k) = int(izz, c_int)
              if(cam4_mode.eq.11) then
                 ray_index     = 0
                 ray_indexnext = idx_n
                 call sources_find_srcalp_interpol(rx4(k), ry4(k), rz4(k), snu_v, anu_v, .false., is_spher=.true.)
                 anu_p4(k) = anu_v
                 if(sources_interpol_jnu) then
                    jnu_p4(k) = snu_v(1)
                    snu_p4(k) = snu_v(1) / (anu_v + 1.d-99)
                 else
                    snu_p4(k) = snu_v(1)
                    jnu_p4(k) = snu_v(1) * (anu_v + 1.d-99)
                 endif
              endif
              active_mask = ior(active_mask, int(bit_k, c_int))
           endif
        endif
     else
        if(rdx4(k).ne.0.d0) then; invdx4(k) = 1.d0 / rdx4(k); else; invdx4(k) = 0.d0; endif
        if(rdy4(k).ne.0.d0) then; invdy4(k) = 1.d0 / rdy4(k); else; invdy4(k) = 0.d0; endif
        if(rdz4(k).ne.0.d0) then; invdz4(k) = 1.d0 / rdz4(k); else; invdz4(k) = 0.d0; endif
        if(cam4_mode.eq.2) then
           call amr_findbasecell(rx4(k), ry4(k), rz4(k), ixx, iyy, izz)
           if(ixx.gt.0) then
              icell4(k)   = int(ixx + ((iyy - 1) + (izz - 1)*amr_grid_ny)*amr_grid_nx, c_int)
              ix4(k)      = int(ixx, c_int)
              iy4(k)      = int(iyy, c_int)
              iz4(k)      = int(izz, c_int)
              active_mask = ior(active_mask, int(bit_k, c_int))
           else
              amrray_ix_curr = -1; amrray_iy_curr = -1; amrray_iz_curr = -1
              call amrray_find_next_location_cart(dsend4(k), rx4(k), ry4(k), rz4(k), &
                   rdx4(k), rdy4(k), rdz4(k), 0, idx_n, ds_v, arr_v, skip_ptr=.true.)
              dsend4(k) = dsend4(k) - ds_v
              if((.not.arr_v).and.(idx_n.gt.0)) then
                 ixx = amrray_ix_next; iyy = amrray_iy_next; izz = amrray_iz_next
                 if(ixx.le.0) call amr_regular_get_ixyz(idx_n, ixx, iyy, izz)
                 icell4(k)   = int(idx_n, c_int)
                 ix4(k)      = int(ixx, c_int)
                 iy4(k)      = int(iyy, c_int)
                 iz4(k)      = int(izz, c_int)
                 active_mask = ior(active_mask, int(bit_k, c_int))
              endif
           endif
        else
           call amr_findcell(rx4(k), ry4(k), rz4(k), a_ptr)
           if(associated(a_ptr)) then
              icell4(k)   = int(a_ptr%leafindex, c_int)
              active_mask = ior(active_mask, int(bit_k, c_int))
           else
              nullify(amrray_cell)
              call amrray_find_next_location_cart(dsend4(k), rx4(k), ry4(k), rz4(k), &
                   rdx4(k), rdy4(k), rdz4(k), 0, idx_n, ds_v, arr_v, levelnext=lev_n, skip_ptr=.true.)
              dsend4(k) = dsend4(k) - ds_v
              if((.not.arr_v).and.(idx_n.gt.0)) then
                 if(need_dx) then
                    deep_lvl(k) = max(deep_lvl(k), int(lev_n, c_int))
                    if((abort_level.ge.0).and.(lev_n.ge.abort_level)) cycle
                 endif
                 if(cam4_mode.eq.13) then
                    ray_index     = 0
                    ray_indexnext = idx_n
                    call sources_find_srcalp_interpol(rx4(k), ry4(k), rz4(k), snu_v, anu_v, .false., is_spher=.false.)
                    anu_p4(k) = anu_v
                    if(sources_interpol_jnu) then
                       jnu_p4(k) = snu_v(1)
                       snu_p4(k) = snu_v(1) / (anu_v + 1.d-99)
                    else
                       snu_p4(k) = snu_v(1)
                       jnu_p4(k) = snu_v(1) * (anu_v + 1.d-99)
                    endif
                 endif
                 icell4(k)   = int(idx_n, c_int)
                 active_mask = ior(active_mask, int(bit_k, c_int))
              endif
           endif
        endif
     endif
  enddo
  !
  ! Persistent 4-ray AVX2 stepping loop
  !
  mirror_i = merge(1_c_int, 0_c_int, amrray_mirror_equator)
  cyclic_i = merge(1_c_int, 0_c_int, amr_cyclic_xyz(3))
  do_cdx_i = merge(1_c_int, 0_c_int, need_dx)
  ijnu_i   = merge(1_c_int, 0_c_int, sources_interpol_jnu)
  maxda_v  = merge(camera_maxdphi, 0.d0, camera_maxdphi.gt.0.d0)
  if(rt_mode.eq.1) then
     c_mode = 1_c_int
  elseif(nst_in.eq.4) then
     c_mode = 2_c_int
  else
     c_mode = 0_c_int
  endif
  do while(active_mask.ne.0_c_int)
     if(cam4_mode.eq.1) then
        if(c_mode.eq.0_c_int) then
           ev_mask = radmc_cam_trace4_spher2d_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), mirror_i, active_mask, &
                0_c_int, do_cdx_i, sub_thresh, camera_refine_criterion, rin2, cav_dx,  &
                amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), cam_sph_topq,     &
                cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp,                    &
                sources_cache_alp, sources_cache_src,                                  &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, dxy2_4, dz2_4, dsend4, v1_4, cdx4,    &
                taustop4, xstop4, ystop4, zstop4, ix4, iy4, icell4, status_out)
        elseif(c_mode.eq.2_c_int) then
           ev_mask = radmc_cam_trace4_spher2d_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), mirror_i, active_mask, &
                2_c_int, do_cdx_i, sub_thresh, camera_refine_criterion, rin2, cav_dx,  &
                amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), cam_sph_topq,     &
                cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp,                    &
                sources_cache_alp, sources_cache_src,                                  &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, dxy2_4, dz2_4, dsend4, val4_st, cdx4, &
                taustop4, xstop4, ystop4, zstop4, ix4, iy4, icell4, status_out)
        else
           ev_mask = radmc_cam_trace4_spher2d_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), mirror_i, active_mask, &
                1_c_int, do_cdx_i, sub_thresh, camera_refine_criterion, rin2, cav_dx,  &
                amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), cam_sph_topq,     &
                cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp,                    &
                sources_cache_alp, dummy_d,                                            &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, dxy2_4, dz2_4, dsend4, v1_4, cdx4,    &
                taustop4, xstop4, ystop4, zstop4, ix4, iy4, icell4, status_out)
        endif
     elseif(cam4_mode.eq.4) then
        if(c_mode.eq.0_c_int) then
           ev_mask = radmc_cam_trace4_spher3d_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), int(amr_grid_nz,c_int),    &
                mirror_i, cyclic_i, active_mask, 0_c_int, do_cdx_i,                        &
                sub_thresh, camera_refine_criterion, rin2, cav_dx,                         &
                amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), amrray_finegrid_ph(1,1,0), &
                cam_sph_topq, cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp,          &
                sources_cache_alp, sources_cache_src,                                      &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, dxy2_4, dz2_4, dsend4, v1_4, cdx4,        &
                taustop4, xstop4, ystop4, zstop4, ix4, iy4, iz4, icell4, status_out)
        elseif(c_mode.eq.2_c_int) then
           ev_mask = radmc_cam_trace4_spher3d_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), int(amr_grid_nz,c_int),    &
                mirror_i, cyclic_i, active_mask, 2_c_int, do_cdx_i,                        &
                sub_thresh, camera_refine_criterion, rin2, cav_dx,                         &
                amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), amrray_finegrid_ph(1,1,0), &
                cam_sph_topq, cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp,          &
                sources_cache_alp, sources_cache_src,                                      &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, dxy2_4, dz2_4, dsend4, val4_st, cdx4,     &
                taustop4, xstop4, ystop4, zstop4, ix4, iy4, iz4, icell4, status_out)
        else
           ev_mask = radmc_cam_trace4_spher3d_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), int(amr_grid_nz,c_int),    &
                mirror_i, cyclic_i, active_mask, 1_c_int, do_cdx_i,                        &
                sub_thresh, camera_refine_criterion, rin2, cav_dx,                         &
                amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), amrray_finegrid_ph(1,1,0), &
                cam_sph_topq, cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp,          &
                sources_cache_alp, dummy_d,                                                &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, dxy2_4, dz2_4, dsend4, v1_4, cdx4,        &
                taustop4, xstop4, ystop4, zstop4, ix4, iy4, iz4, icell4, status_out)
        endif
     elseif(cam4_mode.eq.11) then
        ev_mask = radmc_cam_trace4_2nd_spher2d_avx2( &
             int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), mirror_i, active_mask, &
             ijnu_i, do_cdx_i, maxda_v, sub_thresh, camera_refine_criterion, rin2, cav_dx, &
             amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), cam_sph_topq,     &
             amr_finegrid_xi(1,1,0), amr_finegrid_invdxi(1,1,0),                    &
             amr_finegrid_xi(1,2,0), amr_finegrid_invdxi(1,2,0),                    &
             cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp,                    &
             sources_vertex_anu(1), sources_vertex_snu(1,1),                        &
             rx4, ry4, rz4, rdx4, rdy4, rdz4, dxy2_4, dz2_4, dsend4, v1_4,          &
             anu_p4, snu_p4, jnu_p4, cdx4, ix4, iy4, icell4, status_out)
     elseif(cam4_mode.eq.2) then
        if(c_mode.eq.0_c_int) then
           ev_mask = radmc_cam_trace4_cart_reg_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), int(amr_grid_nz,c_int), &
                active_mask, 0_c_int,                                                   &
                amr_finegrid_xi(1,1,0), amr_finegrid_xi(1,2,0), amr_finegrid_xi(1,3,0), &
                sources_cache_alp, sources_cache_src,                                   &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4, dsend4, v1_4,  &
                taustop4, xstop4, ystop4, zstop4, ix4, iy4, iz4, icell4, status_out)
        elseif(c_mode.eq.2_c_int) then
           ev_mask = radmc_cam_trace4_cart_reg_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), int(amr_grid_nz,c_int), &
                active_mask, 2_c_int,                                                   &
                amr_finegrid_xi(1,1,0), amr_finegrid_xi(1,2,0), amr_finegrid_xi(1,3,0), &
                sources_cache_alp, sources_cache_src,                                   &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4, dsend4, val4_st, &
                taustop4, xstop4, ystop4, zstop4, ix4, iy4, iz4, icell4, status_out)
        else
           ev_mask = radmc_cam_trace4_cart_reg_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), int(amr_grid_nz,c_int), &
                active_mask, 1_c_int,                                                   &
                amr_finegrid_xi(1,1,0), amr_finegrid_xi(1,2,0), amr_finegrid_xi(1,3,0), &
                sources_cache_alp, dummy_d,                                             &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4, dsend4, v1_4,  &
                taustop4, xstop4, ystop4, zstop4, ix4, iy4, iz4, icell4, status_out)
        endif
     elseif(cam4_mode.eq.3) then
        if(amrray_node_nmax.gt.0) then
           if(c_mode.eq.0_c_int) then
              ev_mask = radmc_cam_trace4_cart_amr_avx2( &
                   int(amr_xdim,c_int), int(amr_ydim,c_int), int(amr_zdim,c_int), &
                   active_mask, 0_c_int, do_cdx_i, int(abort_level,c_int),        &
                   amrray_leaf_bounds, amrray_leaf_info, amrray_node_xc, amrray_node_child, &
                   sources_cache_alp, sources_cache_src,                          &
                   rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4,       &
                   dsend4, v1_4, deep_lvl, taustop4, xstop4, ystop4, zstop4, icell4, status_out)
           elseif(c_mode.eq.2_c_int) then
              ev_mask = radmc_cam_trace4_cart_amr_avx2( &
                   int(amr_xdim,c_int), int(amr_ydim,c_int), int(amr_zdim,c_int), &
                   active_mask, 2_c_int, do_cdx_i, int(abort_level,c_int),        &
                   amrray_leaf_bounds, amrray_leaf_info, amrray_node_xc, amrray_node_child, &
                   sources_cache_alp, sources_cache_src,                          &
                   rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4,       &
                   dsend4, val4_st, deep_lvl, taustop4, xstop4, ystop4, zstop4, icell4, status_out)
           else
              ev_mask = radmc_cam_trace4_cart_amr_avx2( &
                   int(amr_xdim,c_int), int(amr_ydim,c_int), int(amr_zdim,c_int), &
                   active_mask, 1_c_int, do_cdx_i, int(abort_level,c_int),        &
                   amrray_leaf_bounds, amrray_leaf_info, amrray_node_xc, amrray_node_child, &
                   sources_cache_alp, dummy_d,                                    &
                   rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4,       &
                   dsend4, v1_4, deep_lvl, taustop4, xstop4, ystop4, zstop4, icell4, status_out)
           endif
        else
           if(c_mode.eq.0_c_int) then
              ev_mask = radmc_cam_trace4_cart_amr_avx2( &
                   int(amr_xdim,c_int), int(amr_ydim,c_int), int(amr_zdim,c_int), &
                   active_mask, 0_c_int, do_cdx_i, int(abort_level,c_int),        &
                   amrray_leaf_bounds, amrray_leaf_info, dummy_d, dummy_i,        &
                   sources_cache_alp, sources_cache_src,                          &
                   rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4,       &
                   dsend4, v1_4, deep_lvl, taustop4, xstop4, ystop4, zstop4, icell4, status_out)
           elseif(c_mode.eq.2_c_int) then
              ev_mask = radmc_cam_trace4_cart_amr_avx2( &
                   int(amr_xdim,c_int), int(amr_ydim,c_int), int(amr_zdim,c_int), &
                   active_mask, 2_c_int, do_cdx_i, int(abort_level,c_int),        &
                   amrray_leaf_bounds, amrray_leaf_info, dummy_d, dummy_i,        &
                   sources_cache_alp, sources_cache_src,                          &
                   rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4,       &
                   dsend4, val4_st, deep_lvl, taustop4, xstop4, ystop4, zstop4, icell4, status_out)
           else
              ev_mask = radmc_cam_trace4_cart_amr_avx2( &
                   int(amr_xdim,c_int), int(amr_ydim,c_int), int(amr_zdim,c_int), &
                   active_mask, 1_c_int, do_cdx_i, int(abort_level,c_int),        &
                   amrray_leaf_bounds, amrray_leaf_info, dummy_d, dummy_i,        &
                   sources_cache_alp, dummy_d,                                    &
                   rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4,       &
                   dsend4, v1_4, deep_lvl, taustop4, xstop4, ystop4, zstop4, icell4, status_out)
           endif
        endif
     else ! cam4_mode == 13 (Cart AMR 2nd-order)
        if(amrray_node_nmax.gt.0) then
           ev_mask = radmc_cam_trace4_2nd_cart_amr_avx2( &
                int(amr_xdim,c_int), int(amr_ydim,c_int), int(amr_zdim,c_int),    &
                active_mask, ijnu_i, do_cdx_i, int(abort_level,c_int),            &
                amrray_leaf_bounds, amrray_leaf_info, amrray_node_xc, amrray_node_child, &
                amr_cell_corners(1,1,1,1), sources_vertex_anu(1), sources_vertex_snu(1,1), &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4,          &
                dsend4, v1_4, anu_p4, snu_p4, jnu_p4, deep_lvl, icell4, status_out)
        else
           ev_mask = radmc_cam_trace4_2nd_cart_amr_avx2( &
                int(amr_xdim,c_int), int(amr_ydim,c_int), int(amr_zdim,c_int),    &
                active_mask, ijnu_i, do_cdx_i, int(abort_level,c_int),            &
                amrray_leaf_bounds, amrray_leaf_info, dummy_d, dummy_i,           &
                amr_cell_corners(1,1,1,1), sources_vertex_anu(1), sources_vertex_snu(1,1), &
                rx4, ry4, rz4, rdx4, rdy4, rdz4, invdx4, invdy4, invdz4,          &
                dsend4, v1_4, anu_p4, snu_p4, jnu_p4, deep_lvl, icell4, status_out)
        endif
     endif
     !
     do k=1,4
        bit_k = ishft(1, k-1)
        if(status_out(k).ne.0_c_int) active_mask = iand(active_mask, int(not(bit_k), c_int))
     enddo
     !
     if(ev_mask.ne.0_c_int) then
        if(is_sph_m) then
           ! Jump across central cavity / polar cone vacuum in scalar
           do k=1,4
              bit_k = ishft(1, k-1)
              if(status_out(k).ne.3_c_int) cycle
              idx_n = 0; arr_v = .false.
              do while((.not.arr_v).and.(idx_n.eq.0))
                 amrray_ix_curr = -1; amrray_iy_curr = -1; amrray_iz_curr = -1
                 call amrray_find_next_location_spher(dsend4(k), rx4(k), ry4(k), rz4(k), &
                      rdx4(k), rdy4(k), rdz4(k), 0, idx_n, ds_v, arr_v)
                 dsend4(k) = dsend4(k) - ds_v
                 if(need_dx) then
                    if(idx_n.gt.0) then
                       ixx = amrray_ix_next; iyy = amrray_iy_next; izz = amrray_iz_next
                       if(ixx.le.0) call amr_regular_get_ixyz(idx_n, ixx, iyy, izz)
                       r_l    = sqrt(rx4(k)**2 + ry4(k)**2 + rz4(k)**2)
                       proj_l = abs(rdx4(k)*rx4(k) + rdy4(k)*ry4(k) + rdz4(k)*rz4(k)) / r_l
                       az_l   = abs(rdz4(k))
                       dumt_l = cam_sph_rc(ixx) * cam_sph_tht(iyy)
                       dump_l = cam_sph_rc(ixx) * cam_sph_thp(iyy)
                       cdx4(k) = min(cdx4(k), max(cam_sph_dumr(ixx), &
                            min(dumt_l, dump_l, (az_l*dumt_l + (1.d0-az_l)*dump_l)*proj_l)))
                    else
                       dotp_l = rdx4(k)*rx4(k) + rdy4(k)*ry4(k) + rdz4(k)*rz4(k)
                       bx_l = rx4(k) - dotp_l*rdx4(k)
                       by_l = ry4(k) - dotp_l*rdy4(k)
                       bz_l = rz4(k) - dotp_l*rdz4(k)
                       if(bx_l**2 + by_l**2 + bz_l**2 .le. rin2) cdx4(k) = min(cdx4(k), cav_dx)
                    endif
                    if((sub_thresh.gt.0.d0).and.(sub_thresh.gt.cdx4(k)*camera_refine_criterion)) then
                       arr_v = .true.; idx_n = 0; exit
                    endif
                 endif
              enddo
              if((.not.arr_v).and.(idx_n.gt.0)) then
                 ixx = amrray_ix_next; iyy = amrray_iy_next; izz = amrray_iz_next
                 if(ixx.le.0) call amr_regular_get_ixyz(idx_n, ixx, iyy, izz)
                 icell4(k)   = int(idx_n, c_int)
                 ix4(k)      = int(ixx, c_int)
                 iy4(k)      = int(iyy, c_int)
                 if(cam4_mode.eq.4) iz4(k) = int(izz, c_int)
                 if(cam4_mode.eq.11) then
                    ray_index     = 0
                    ray_indexnext = idx_n
                    call sources_find_srcalp_interpol(rx4(k), ry4(k), rz4(k), snu_v, anu_v, .false., is_spher=.true.)
                    anu_p4(k) = anu_v
                    if(sources_interpol_jnu) then
                       jnu_p4(k) = snu_v(1)
                       snu_p4(k) = snu_v(1) / (anu_v + 1.d-99)
                    else
                       snu_p4(k) = snu_v(1)
                       jnu_p4(k) = snu_v(1) * (anu_v + 1.d-99)
                    endif
                 endif
                 active_mask = ior(active_mask, int(bit_k, c_int))
              endif
           enddo
        elseif(cam4_mode.eq.2) then
           ! Resolve rare exact grid-edge tie via 1 scalar step (regular Cartesian)
           do k=1,4
              bit_k = ishft(1, k-1)
              if(status_out(k).ne.4_c_int) cycle
              ic_old = icell4(k)
              px_old = rx4(k); py_old = ry4(k); pz_old = rz4(k)
              amrray_ix_curr = ix4(k); amrray_iy_curr = iy4(k); amrray_iz_curr = iz4(k)
              call amrray_find_next_location_cart(dsend4(k), rx4(k), ry4(k), rz4(k), &
                   rdx4(k), rdy4(k), rdz4(k), ic_old, idx_n, ds_v, arr_v, skip_ptr=.true.)
              dsend4(k) = dsend4(k) - ds_v
              if(rt_mode.eq.0) then
                 xp = sources_cache_alp(1,ic_old) * ds_v
                 if(xp.gt.0.d0) then
                    if(xp.gt.1d-4) then
                       if(xp.gt.700.d0) then; ex_v = 0.d0; ex1_v = 1.d0
                       else; ex_v = exp(-xp); ex1_v = 1.d0 - ex_v; endif
                    else
                       ex1_v = xp
                       ex_v  = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                    endif
                    if(nst_in.eq.4) then
                       val4_st(1:4,k) = ex_v * val4_st(1:4,k) + ex1_v * sources_cache_src(1,1:4,ic_old)
                    else
                       v1_4(k) = ex_v * v1_4(k) + ex1_v * sources_cache_src(1,1,ic_old)
                    endif
                 endif
              else
                 dtau1  = sources_cache_alp(1,ic_old) * ds_v
                 dummy2 = v1_4(k) + dtau1
                 if(dummy2.ge.taustop4(k)) then
                    if(taustop4(k).gt.0.d0) then
                       epstau = (taustop4(k) - v1_4(k)) / dtau1
                       xstop4(k) = px_old + epstau * (rx4(k) - px_old)
                       ystop4(k) = py_old + epstau * (ry4(k) - py_old)
                       zstop4(k) = pz_old + epstau * (rz4(k) - pz_old)
                    endif
                    taustop4(k) = 1.d91
                    v1_4(k) = dummy2
                    arr_v = .true.
                 else
                    v1_4(k) = dummy2
                 endif
              endif
              if((.not.arr_v).and.(idx_n.gt.0)) then
                 ixx = amrray_ix_next; iyy = amrray_iy_next; izz = amrray_iz_next
                 if(ixx.le.0) call amr_regular_get_ixyz(idx_n, ixx, iyy, izz)
                 icell4(k)   = int(idx_n, c_int)
                 ix4(k)      = int(ixx, c_int)
                 iy4(k)      = int(iyy, c_int)
                 iz4(k)      = int(izz, c_int)
                 active_mask = ior(active_mask, int(bit_k, c_int))
              endif
           enddo
        else ! cam4_mode == 3 or 13 (Cart AMR tie fallback)
           do k=1,4
              bit_k = ishft(1, k-1)
              if(status_out(k).ne.4_c_int) cycle
              ic_old = icell4(k)
              px_old = rx4(k); py_old = ry4(k); pz_old = rz4(k)
              call amrray_find_next_location_cart(dsend4(k), rx4(k), ry4(k), rz4(k), &
                   rdx4(k), rdy4(k), rdz4(k), ic_old, idx_n, ds_v, arr_v, levelnext=lev_n, skip_ptr=.true.)
              dsend4(k) = dsend4(k) - ds_v
              if(cam4_mode.eq.13) then
                 ray_index     = ic_old
                 ray_indexnext = idx_n
                 call sources_find_srcalp_interpol(rx4(k), ry4(k), rz4(k), snu_v, anu_v, .false., is_spher=.false.)
                 ac_s = anu_v
                 if(sources_interpol_jnu) then
                    jc_s = snu_v(1)
                    sc_s = snu_v(1) / (ac_s + 1.d-99)
                 else
                    sc_s = snu_v(1)
                    jc_s = snu_v(1) * (ac_s + 1.d-99)
                 endif
                 half_ds_s = 0.5d0 * ds_v
                 dtau1     = (anu_p4(k) + ac_s) * half_ds_s
                 if(sources_interpol_jnu) then
                    tmax_s = (jnu_p4(k) + jc_s) * half_ds_s
                 else
                    tmax_s = (anu_p4(k)*snu_p4(k) + ac_s*sc_s) * half_ds_s
                 endif
                 if(dtau1.gt.1.d-6) then
                    if(dtau1.gt.709.d0) then; xp = 0.d0; else; xp = exp(-dtau1); endif
                    e0_s = 1.d0 - xp; e1_s = dtau1 - e0_s
                    bx_s = e1_s / dtau1; ax_s = e0_s - bx_s
                 else
                    ax_s = 0.5d0 * dtau1; bx_s = 0.5d0 * dtau1; xp = 1.d0 - dtau1
                 endif
                 if(dtau1.gt.1.d-9) then
                    qdr_s = ax_s * snu_p4(k) + bx_s * sc_s
                 else
                    qdr_s = tmax_s
                 endif
                 if(qdr_s.gt.tmax_s) qdr_s = tmax_s
                 v1_4(k)   = xp * v1_4(k) + qdr_s
                 anu_p4(k) = ac_s; snu_p4(k) = sc_s; jnu_p4(k) = jc_s
              elseif(rt_mode.eq.0) then
                 xp = sources_cache_alp(1,ic_old) * ds_v
                 if(xp.gt.0.d0) then
                    if(xp.gt.1d-4) then
                       if(xp.gt.700.d0) then; ex_v = 0.d0; ex1_v = 1.d0
                       else; ex_v = exp(-xp); ex1_v = 1.d0 - ex_v; endif
                    else
                       ex1_v = xp
                       ex_v  = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                    endif
                    if(nst_in.eq.4) then
                       val4_st(1:4,k) = ex_v * val4_st(1:4,k) + ex1_v * sources_cache_src(1,1:4,ic_old)
                    else
                       v1_4(k) = ex_v * v1_4(k) + ex1_v * sources_cache_src(1,1,ic_old)
                    endif
                 endif
              else
                 dtau1  = sources_cache_alp(1,ic_old) * ds_v
                 dummy2 = v1_4(k) + dtau1
                 if(dummy2.ge.taustop4(k)) then
                    if(taustop4(k).gt.0.d0) then
                       epstau = (taustop4(k) - v1_4(k)) / dtau1
                       xstop4(k) = px_old + epstau * (rx4(k) - px_old)
                       ystop4(k) = py_old + epstau * (ry4(k) - py_old)
                       zstop4(k) = pz_old + epstau * (rz4(k) - pz_old)
                    endif
                    taustop4(k) = 1.d91
                    v1_4(k) = dummy2
                    arr_v = .true.
                 else
                    v1_4(k) = dummy2
                 endif
              endif
              if((.not.arr_v).and.(idx_n.gt.0)) then
                 if(need_dx) then
                    deep_lvl(k) = max(deep_lvl(k), int(lev_n, c_int))
                    if((abort_level.ge.0).and.(lev_n.ge.abort_level)) cycle
                 endif
                 icell4(k)   = int(idx_n, c_int)
                 active_mask = ior(active_mask, int(bit_k, c_int))
              endif
           enddo
        endif
     endif
  enddo
  !
  if(nst_in.eq.1) val4_st(1,1:4) = v1_4(1:4)
  if(need_dx.and.(.not.is_sph_m)) then
     do k=1,4
        if(iand(lane_mask_in, ishft(1, k-1)).ne.0) then
           cdx4(k) = dx_base_l / dble(ishft(1, int(deep_lvl(k))))
        endif
     enddo
  endif
  if(rt_mode.eq.1) then
     do k=1,4
        if(iand(lane_mask_in, ishft(1, k-1)).eq.0) cycle
        if(xstop4(k).gt.-1.d90) then
           if(.not.camera_localobserver) then
              xbk = xstop4(k) - camera_pointing_position(1)
              ybk = ystop4(k) - camera_pointing_position(2)
              spy = camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
              ybk = spy
              zbk = zstop4(k) - camera_pointing_position(3)
              spz = -camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
              dstop4(k) = spz
           else
              dstop4(k) = sqrt((camera_observer_position(1)-xstop4(k))**2 + &
                               (camera_observer_position(2)-ystop4(k))**2 + &
                               (camera_observer_position(3)-zstop4(k))**2)
           endif
        endif
     enddo
  endif
end subroutine camera_trace4_quad_cached

!-------------------------------------------------------------------------
!            SET THE STARTING POINT AND DIRECTION OF RAY IN IMAGE
!
! Note: this subroutine will also set the S-vector for polarization,
!       which is a variable in the rtglobal_module.f90 module.
!-------------------------------------------------------------------------
subroutine camera_set_ray(px,py,x,y,z,dirx,diry,dirz,distance)
  implicit none
  double precision :: px,py
  double precision :: x,y,z
  double precision :: xbk,ybk,zbk
  double precision :: dirx,diry,dirz
  double precision :: distance,dum,shift,dumy,dumz,cs,sn
  !
  ! Fast path using precomputed image basis for observer at infinity
  !
  if(cam_ray_precomp_valid.and.(.not.camera_localobserver)) then
     x        = cam_ray_orig(1) + px * cam_ray_ux(1) + py * cam_ray_uy(1)
     y        = cam_ray_orig(2) + px * cam_ray_ux(2) + py * cam_ray_uy(2)
     z        = cam_ray_orig(3) + px * cam_ray_ux(3) + py * cam_ray_uy(3)
     dirx     = cam_ray_dir0(1)
     diry     = cam_ray_dir0(2)
     dirz     = cam_ray_dir0(3)
     distance = 1d99
     if(camera_stokesvector) then
        ray_cart_svec(1) = cam_ray_svec0(1)
        ray_cart_svec(2) = cam_ray_svec0(2)
        ray_cart_svec(3) = cam_ray_svec0(3)
     endif
     return
  endif
  !
  ! First find out how far we should push the starting points of the ray
  ! back to be absolutely sure that the start behind the object.
  !
  if(camera_localobserver) then
     shift = sqrt( camera_observer_position(1)**2 + &
                   camera_observer_position(2)**2 + &
                   camera_observer_position(3)**2 ) 
  else
     shift = sqrt( camera_pointing_position(1)**2 + &
                   camera_pointing_position(2)**2 + &
                   camera_pointing_position(3)**2 ) 
  endif
  !
  ! If star_maxexterndist>0
  !
  if(star_maxexterndist.gt.0.d0) then
     shift = shift + 2*star_maxexterndist
  endif
  !
  ! Grid dependent stuff
  !
  if(igrid_type.lt.100) then
     !
     ! Regular and AMR grids
     !
     if(igrid_coord.lt.100) then
        !
        ! Cartesian coordinates
        !
        if(igrid_coord.eq.10) then
           if(camera_observer_cos_theta.eq.0.d0) then
              write(stdo,*) 'ERROR: In plane-parallel grid you cannot choose'
              write(stdo,*) '       cos(theta)=0 for the camera.'
              stop
           endif
           shift = shift + sqrt(3.d0)*max(abs(amr_grid_xi(1,3)),&
                            abs(amr_grid_xi(amr_grid_nz+1,3)))/ &
                            abs(camera_observer_cos_theta)
        elseif(igrid_coord.eq.20) then
           if(camera_observer_cos_theta.eq.0.d0) then
              write(stdo,*) 'ERROR: In pencil-parallel grid you cannot choose'
              write(stdo,*) '       cos(theta)=0 for the camera.'
              stop
           endif
           shift = shift + sqrt(3.d0)*max(abs(amr_grid_xi(1,2)),&
                            abs(amr_grid_xi(amr_grid_ny+1,2)),  &
                            abs(amr_grid_xi(1,3)),              &
                            abs(amr_grid_xi(amr_grid_nz+1,3)))/ &
                            abs(camera_observer_cos_theta)
        else
           shift = shift + sqrt(3.d0)*max(abs(amr_grid_xi(1,1)),&
                                       abs(amr_grid_xi(amr_grid_nx+1,1)),&
                                       abs(amr_grid_xi(1,2)),&
                                       abs(amr_grid_xi(amr_grid_ny+1,2)),&
                                       abs(amr_grid_xi(1,3)),&
                                       abs(amr_grid_xi(amr_grid_nz+1,3)))
        endif
     elseif(igrid_coord.lt.200) then
        !
        ! Spherical coordinates
        !
        shift = shift + amr_grid_xi(amr_grid_nx+1,1)
     else
        stop 612
     endif
  else
     write(stdo,*) 'ERROR in camera module: non-regular grids not yet ready'
     stop
  endif
  shift = shift*3        ! For safety, put it even further back
  !
  ! Switch between perspective view from a local observer (if localobserver==.true.),
  ! or from an observer 'infinitely far' away (if localobserver==.false.)
  !
  if(camera_localobserver) then
     !
     ! Local perspective: an observer close to (or inside) the object.
     ! Use the camera_observer_position() array to find the rotation
     ! and other things. Moreover, px and py are now to be interpreted
     ! as angular coordinates (in radian).
     !
     ! Check
     !
     if(camera_stokesvector) then
        write(stdo,*) 'ERROR: Cannot use full Stokes vector in local observer mode...'
        stop
     endif
     !
     ! First make the position, which is at the observer at the moment
     ! 
     x   = camera_observer_position(1)
     y   = camera_observer_position(2)
     z   = camera_observer_position(3)
     !
     ! Now make the 3-D direction vector, depending on which
     ! projection type we use.
     !
     if(camera_localobs_projection.eq.1) then
        !
        ! Simply project onto a flat screen
        !
        dirx = -px
        diry = -py
        dum  = dirx**2 + diry**2
        if(dum.gt.10.d0) then
           write(stdo,*) 'ERROR in camera module: angular coordinates of image'
           write(stdo,*) '      are out of range.'
           stop
        endif
        dum  = 1.d0/sqrt(dum + 1.d0)
        dirx = dirx*dum
        diry = diry*dum
        dirz = dum
     elseif(camera_localobs_projection.eq.2) then
        !
        ! Project onto a sphere: the center of the image is one point on the
        ! sphere. The px and py now point the way along the sphere to the
        ! direction we want to have. 
        !
        dum  = sqrt(px**2+py**2)
        if(dum.gt.0.d0) then
           dirx = -px/dum
           diry = -py/dum
           dirz = cos(dum)
           dum  = sin(dum)
           dirx = dirx*dum
           diry = diry*dum
        else
           dirx = 0.d0
           diry = 0.d0
           dirz = 1.d0
        endif
        !
     else
        write(stdo,*) 'ERROR in camera module: projection type ',camera_localobs_projection,' not known.'
        stop
     endif
     !
     ! Apply a rotation to allow the zenith of the projection to be above 
     ! the pointing direction (so that the viewer in a dome does not have
     ! to always look straight up).
     !
     cs   = cos(camera_localobs_zenith/57.295780d0)
     sn   = sin(camera_localobs_zenith/57.295780d0)
     dumy = diry
     dumz = dirz
     diry =  cs * dumy - sn * dumz
     dirz =  sn * dumy + cs * dumz
     !
     ! The 'position angle' is such that positive z is 'up' and negative z
     ! is 'down'. With that definition the camera is always oriented
     ! 'horizontally' as one would hold a handheld camera. Only with 
     ! the camera_pointing_degr_posang one can change this.
     !
     ! The exact distance for the ray to travel is precisely 'shift'
     !
     distance = shift
     !
  else
     !
     ! Observer at infinite distance (usually OK for astronomical observations).
     ! Use the angles theta and phi to rotate.
     !
     ! First make the starting position in the x-y plane, with z=0
     !
     x = px
     y = py
     z = 0.d0
     !
     ! Now make the direction vector
     !
     dirx = 0.d0
     diry = 0.d0
     dirz = 1.d0   ! Note: direction of light propatation, i.e. toward observer
     !
     ! Set distance to observer to infinity (=1d99)
     !
     distance = 1d99
     !
     ! For the camera at infinity we must, in addition to the direction
     ! vectors (see below) also rotate the x,y,z positions, while for the
     ! perspective view we only rotate the direction vector. 
     !
     ! NOTE: We use the right-hand-rule for the orientation of the 
     !       x,y,z axes. So if you look at the x-y plane from the top,
     !       with the z-axis pointing toward you, then the x and y 
     !       axes are pointing in the usual way: positive x toward the
     !       right, positive y toward the top. Note that this is also
     !       the convention for the images.
     !
     ! First a rotation of the camera itself. The camera is rotated
     ! in clockwise direction. Therefore, on the camera CCD any image is 
     ! rotated in counter-clockwise direction. 
     !
     xbk = x
     ybk = y
     x   = camera_pointing_cos_posang * xbk + camera_pointing_sin_posang * ybk
     y   =-camera_pointing_sin_posang * xbk + camera_pointing_cos_posang * ybk
     !
     ! Then a rotation in the y,z plane, i.e. going from pole-on
     ! to more face-on (if a disk is assumed to be present in the x-y plane)
     !
     ybk = y
     zbk = z
     y   = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
     z   = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
     !
     ! Then a rotation in the x,y plane, rotating horizontally around
     ! the object. If the camera looks toward the object, then the
     ! camera now moves to the left (clockwise around the object).
     !
     xbk = x
     ybk = y
     x   = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
     y   =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
     !
     ! Now shift the entire stuff toward the point of focus
     !
     x   = x + camera_pointing_position(1)
     y   = y + camera_pointing_position(2)
     z   = z + camera_pointing_position(3)
     !
  endif
  !
  ! Now perform the rotation of the direction vectors
  ! 
  ! NOTE: We use the right-hand-rule for the orientation of the 
  !       x,y,z axes. So if you look at the x-y plane from the top,
  !       with the z-axis pointing toward you, then the x and y 
  !       axes are pointing in the usual way: positive x toward the
  !       right, positive y toward the top. Note that this is also
  !       the convention for the images.
  !
  ! First a rotation of the camera itself. The camera is rotated
  ! in clockwise direction. Therefore, on the camera CCD any image is 
  ! rotated in counter-clockwise direction. Note: this is only
  ! necessary for the direction vectors in the perspective mode, hence
  ! the if-statement.
  !
  if(camera_localobserver) then
     xbk  = dirx
     ybk  = diry
     dirx = camera_pointing_cos_posang * xbk + camera_pointing_sin_posang * ybk
     diry =-camera_pointing_sin_posang * xbk + camera_pointing_cos_posang * ybk
  endif
  !
  ! Then a rotation in the y,z plane, i.e. going from pole-on
  ! to more face-on (if a disk is assumed to be present in the x-y plane)
  !
  ybk  = diry
  zbk  = dirz
  diry = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
  dirz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
  !
  ! Then a rotation in the x,y plane, rotating horizontally around
  ! the object. If the camera looks toward the object, then the
  ! camera now moves to the left (clockwise around the object).
  !
  xbk  = dirx
  ybk  = diry
  dirx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
  diry =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
  if(abs(dirx**2+diry**2+dirz**2-1.d0).gt.1d-6) then
     write(stdo,*) 'ERROR in camera module: direction vector not OK.'
     write(stdo,*) dirx,diry,dirz
     stop
  endif
  !
  ! If polarization, then set the S-vector
  !
  if(camera_stokesvector) then
     !
     ! Set the initial vector
     !
     ray_cart_svec(1) = 0.d0
     ray_cart_svec(2) = 1.d0    ! The S-vector points in the positive y-direction in the image
     ray_cart_svec(3) = 0.d0
     !
     ! Rotate camera along its axis
     !
     xbk  = ray_cart_svec(1)
     ybk  = ray_cart_svec(2)
     ray_cart_svec(1) = camera_pointing_cos_posang * xbk + camera_pointing_sin_posang * ybk
     ray_cart_svec(2) =-camera_pointing_sin_posang * xbk + camera_pointing_cos_posang * ybk
     !
     ! Then a rotation in the y,z plane, i.e. going from pole-on
     ! to more face-on (if a disk is assumed to be present in the x-y plane)
     !
     ybk  = ray_cart_svec(2)
     zbk  = ray_cart_svec(3)
     ray_cart_svec(2) = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
     ray_cart_svec(3) = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
     !
     ! Then a rotation in the x,y plane, rotating horizontally around
     ! the object. If the camera looks toward the object, then the
     ! camera now moves to the left (clockwise around the object).
     !
     xbk  = ray_cart_svec(1)
     ybk  = ray_cart_svec(2)
     ray_cart_svec(1) = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
     ray_cart_svec(2) =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
     if(abs(ray_cart_svec(1)**2+ray_cart_svec(2)**2+ray_cart_svec(3)**2-1.d0).gt.1d-6) then
        write(stdo,*) 'ERROR in camera module: S-vector not OK.'
        write(stdo,*) ray_cart_svec(1:3)
        stop
     endif
  endif
  !
  ! Now shift
  !
  x = x - shift * dirx
  y = y - shift * diry
  z = z - shift * dirz
  !
end subroutine camera_set_ray


!-------------------------------------------------------------------------
!            SET THE STARTING POINT AND DIRECTION FOR THE STARS
!
! Note: this subroutine will also set the S-vector for polarization,
!       which is a variable in the rtglobal_module.f90 module.
!-------------------------------------------------------------------------
subroutine camera_set_ray_stars_pntsrc(istar,x,y,z,dirx,diry,dirz,px,py,distance)
  implicit none
  integer :: istar
  double precision :: x,y,z
  double precision :: xbk,ybk,zbk
  double precision :: dirx,diry,dirz
  double precision :: px,py
  double precision :: distance
  !
  ! Check
  !
  if(.not.allocated(star_pos)) then
     write(stdo,*) 'ERROR in camera module: star positions not allocated'
     stop
  endif
  if((istar.lt.1).or.(istar.gt.nstars)) then
     write(stdo,*) 'ERROR in camera module: istar out of range'
     stop
  endif
  !
  ! The starting position is clearly the star position
  !
  ! NOTE: The stars are treated as point sources!!!
  !
  x   = star_pos(1,istar)
  y   = star_pos(2,istar)
  z   = star_pos(3,istar)
  !
  ! Check which perspective we use
  !
  if(camera_localobserver) then
     !
     ! If the local perspective is used
     !
     ! Check
     !
     if(camera_stokesvector) then
        write(stdo,*) 'ERROR: Cannot use Stokes vector in local observer mode...'
        stop
     endif
     !
     ! Make the direction vector, pointing toward the observer
     ! At the same time also compute the distance
     !
     dirx  = camera_observer_position(1) - star_pos(1,istar)
     diry  = camera_observer_position(2) - star_pos(2,istar)
     dirz  = camera_observer_position(3) - star_pos(3,istar)
     distance = sqrt( dirx**2 + diry**2 + dirz**2 )
     dirx  = dirx / distance
     diry  = diry / distance
     dirz  = dirz / distance
     !
     ! Find the location on the image
     !
     ! A rotation in the x,y plane, rotating horizontally around
     ! the object. 
     !
     xbk   = -dirx
     ybk   = -diry
     px    = camera_observer_cos_phi * xbk - camera_observer_sin_phi * ybk
     py    = camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
     !
     ! Then a rotation in the y,z plane
     !
     ybk   = py
     zbk   = -dirz
     py    = camera_observer_cos_theta * ybk + camera_observer_sin_theta * zbk
     !
  else
     !
     ! If observer-at-infinity is used
     !
     ! Make the direction vector
     !
     dirx = 0.d0
     diry = 0.d0
     dirz = 1.d0
     ybk  = diry
     zbk  = dirz
     diry = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
     dirz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
     xbk  = dirx
     ybk  = diry
     dirx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
     diry =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
     if(abs(dirx**2+diry**2+dirz**2-1.d0).gt.1d-6) then
        write(stdo,*) 'ERROR in camera module: direction vector not OK.'
        write(stdo,*) dirx,diry,dirz
        stop
     endif
     !
     ! If polarization, then set the S-vector
     !
     if(camera_stokesvector) then
        !
        ! Set the initial vector
        !
        ray_cart_svec(1) = 0.d0
        ray_cart_svec(2) = 1.d0    ! The S-vector points in the positive y-direction in the image
        ray_cart_svec(3) = 0.d0
        !
        ! Rotate camera along its axis
        !
        xbk  = ray_cart_svec(1)
        ybk  = ray_cart_svec(2)
        ray_cart_svec(1) = camera_pointing_cos_posang * xbk + camera_pointing_sin_posang * ybk
        ray_cart_svec(2) =-camera_pointing_sin_posang * xbk + camera_pointing_cos_posang * ybk
        !
        ! Then a rotation in the y,z plane, i.e. going from pole-on
        ! to more face-on (if a disk is assumed to be present in the x-y plane)
        !
        ybk  = ray_cart_svec(2)
        zbk  = ray_cart_svec(3)
        ray_cart_svec(2) = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
        ray_cart_svec(3) = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
        !
        ! Then a rotation in the x,y plane, rotating horizontally around
        ! the object. If the camera looks toward the object, then the
        ! camera now moves to the left (clockwise around the object).
        !
        xbk  = ray_cart_svec(1)
        ybk  = ray_cart_svec(2)
        ray_cart_svec(1) = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
        ray_cart_svec(2) =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
        if(abs(ray_cart_svec(1)**2+ray_cart_svec(2)**2+ray_cart_svec(3)**2-1.d0).gt.1d-6) then
           write(stdo,*) 'ERROR in camera module: S-vector not OK.'
           write(stdo,*) ray_cart_svec(1:3)
           stop
        endif
     endif
     !
     ! Find the location on the image
     !
     ! A rotation in the x,y plane, rotating horizontally around
     ! the object. 
     !
     xbk   = x - camera_pointing_position(1)
     ybk   = y - camera_pointing_position(2)
     px    = camera_observer_cos_phi * xbk - camera_observer_sin_phi * ybk
     py    = camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
     !
     ! Then a rotation in the y,z plane
     !
     ybk   = py
     zbk   = z - camera_pointing_position(3)
     py    = camera_observer_cos_theta * ybk + camera_observer_sin_theta * zbk
     !
     ! The distance is infinite
     ! 
     distance = 1d99
  endif
  !
end subroutine camera_set_ray_stars_pntsrc


!-------------------------------------------------------------------------
!                    RAY TRACE THROUGH THE MODEL
!
! This is the normal ray-tracing routine (see also the subroutine
! camera_ray1d_raytrace which is an alternative). 
!-------------------------------------------------------------------------
subroutine camera_serial_raytrace(nrfreq,inu0,inu1,x,y,z,dx,dy,dz,distance,   &
                           celldxmin,intensity,need_celldxmin,subpix_thresh)
  implicit none
  !GCC$ builtin (exp) attributes simd (notinbranch) if('x86_64')
  double precision :: x,y,z,dx,dy,dz,dum,distance,celldxmin
  double precision :: r,theta,phi
  double precision :: intensity(1:nrfreq,1:4)
  logical, optional, intent(in) :: need_celldxmin
  double precision, optional, intent(in) :: subpix_thresh
  integer :: ispec,nrfreq,deepestlevel,istar_loc,k_cache,nf_c,k_m
  integer :: inu,levelnext,itemplate,inu0,inu1,iddr
  integer :: ip_m,ic_m,itmp_m,k0_m,k1_m
  logical :: arrived,do_celldxmin,do_early_abort,use_cache,use_cache_2d,use_vmulti,any_jump,need_jnu_m
  logical :: is_cart_reg_c,is_cart_flat_c,is_spher_2d_c,is_spher_3d_c,has_sph_c,no_sph_c,skip_ptr_c,use_maxda_c
  logical :: can_c_1st_sph2d,can_c_2nd_sph2d
  integer(c_int) :: ix_c,iy_c,ic_c,st_c,mirror_c,do_cdx_c,ijnu_c2,nojnu0_c
  double precision :: rin2_c,cav_dx_c,maxda_c
  double precision :: xp,xp1,xp_max,ex_v,ex1_v,ex_s,min_alp
  double precision :: invdx_r,invdy_r,invdz_r,dxy2_r,dz2_r
  double precision :: amax_m(1:2),half_ds,dtau_max_seg,dtau_blk,dtau_min_blk,xp_blk,xp_min_blk
  double precision :: ap_s,ac_s,sp_s,sc_s,tmax_s,qdr_s,jp_s,jc_s
  double precision :: dummy,dummy2,epstau,thresh_val,dx_base
  double precision :: dumm,dumr,dumt,dump,dumx,dumy,dumz,thscale
  double precision :: src(1:nrfreq,1:4),alp(1:nrfreq)
  type(amr_branch), pointer :: a,b
  doubleprecision :: bxi(1:2,1:3),bxc(1:3)
  doubleprecision :: anu_prev,snu_prev(1:4),jnu_prev(1:4)
  doubleprecision :: anu_curr,snu_curr(1:4),jnu_curr(1:4)
  doubleprecision :: ln_anu_prev,ln_jnu_prev,ln_anu_curr,ln_jnu_curr
  doubleprecision :: lorentz_prev,lorentz_end
  doubleprecision :: dtau1,e0,e1,ax,bx,proj,dnu_j,nu_lo,nu_hi
  doubleprecision :: nstp,nu,nu0,nu0_prev,nu0_curr
  doubleprecision :: ap,jp(1:4),sp(1:4),ac,jc(1:4),sc(1:4),theomax(1:4),qdr(1:4)
  doubleprecision :: duc,eps,eps1,eps0,temp,resol,margin
  integer :: nsteps,iline,ilactive,istep,idir
  integer :: ixx,iyy,izz,bc_idir,bc_ilr
  double precision :: xbk,ybk,zbk,spx,spy,spz,rx1,ry1,rz1,rx0,ry0,rz0
  !
  do_celldxmin = .true.
  if(present(need_celldxmin)) do_celldxmin = need_celldxmin
  do_early_abort = .false.
  thresh_val     = -1.d0
  if(present(subpix_thresh)) then
     if(subpix_thresh.gt.0.d0) then
        do_early_abort = .true.
        thresh_val     = subpix_thresh
     endif
  endif
  nf_c = inu1 - inu0 + 1
  use_cache = sources_cache_active .and. (sources_cache_inu0.eq.inu0) .and. &
              (sources_cache_inu1.eq.inu1) .and. (.not.camera_secondorder)
  use_cache_2d = sources_cache_2daniso .and. (sources_cache_inu0.eq.inu0) .and. &
                 (sources_cache_inu1.eq.inu1) .and. (.not.camera_secondorder) .and. &
                 (camera_tracemode.eq.1) .and. (nf_c.eq.1)
  use_vmulti = camera_secondorder .and. (inu1.gt.inu0) .and. &
               sources_vertex_multi_active .and. (sources_vertex_multi_inu0.eq.inu0) .and. &
               (sources_vertex_multi_inu1.eq.inu1)
  !
  ! Do checks
  !
  if(nrfreq.ne.camera_nrfreq) stop 9301
  if(debug_check_all.eq.1) then
     dum = sqrt(dx**2 + dy**2 + dz**2)
     if(abs(dum-1.d0).gt.1d-6) stop 3487
     if(.not.rt_incl_dust) then
        write(stdo,*) 'ERROR in camera_serial_raytrace: dust is not activated...'
        stop
     endif
  endif
  if(camera_secondorder.and.(inu0.ne.inu1).and.(.not.use_vmulti)) then
     write(stdo,*) 'ERROR: With second order integration it is impossible to '
     write(stdo,*) 'raytrace multiple frequencies at the same time'
     stop
  endif
  need_jnu_m = .false.
  ip_m = 1
  ic_m = 2
  amax_m(1:2) = 0.d0
  if(use_vmulti) then
     need_jnu_m = sources_interpol_jnu .or. camera_catch_doppler_line .or. camera_stokesvector
     if(allocated(anu_m)) then
        if(size(anu_m,1).ne.nf_c) deallocate(anu_m)
     endif
     if(.not.allocated(anu_m)) allocate(anu_m(1:nf_c,1:2))
     if(allocated(snu_m)) then
        if(size(snu_m,1).ne.nf_c) deallocate(snu_m)
     endif
     if(.not.allocated(snu_m)) allocate(snu_m(1:nf_c,1:4,1:2))
     anu_m(1:nf_c,1:2) = 0.d0
     if(camera_stokesvector) then
        snu_m(1:nf_c,1:4,1:2) = 0.d0
     else
        snu_m(1:nf_c,1,1:2) = 0.d0
     endif
     if(need_jnu_m) then
        if(allocated(jnu_m)) then
           if(size(jnu_m,1).ne.nf_c) deallocate(jnu_m)
        endif
        if(.not.allocated(jnu_m)) allocate(jnu_m(1:nf_c,1:4,1:2))
        if(camera_stokesvector) then
           jnu_m(1:nf_c,1:4,1:2) = 0.d0
        else
           jnu_m(1:nf_c,1,1:2) = 0.d0
        endif
     endif
     if(camera_catch_doppler_line) then
        if(allocated(ln_anu_m)) then
           if(size(ln_anu_m,1).ne.nf_c) deallocate(ln_anu_m,ln_jnu_m,nsteps_m)
        endif
        if(.not.allocated(ln_anu_m)) allocate(ln_anu_m(1:nf_c,1:2), ln_jnu_m(1:nf_c,1:2), nsteps_m(1:nf_c))
        ln_anu_m(1:nf_c,1:2) = 0.d0
        ln_jnu_m(1:nf_c,1:2) = 0.d0
        nsteps_m(1:nf_c)     = 0
     endif
  endif
  istar_loc = 0
  if((igrid_type.lt.100).and.(igrid_coord.lt.100)) then
     dx_base = amr_grid_xi(2,1) - amr_grid_xi(1,1)
  else
     dx_base = 0.d0
  endif
  !
  ! Set defaults
  !
  anu_prev      = 0.d0
  snu_prev(1:4) = 0.d0
  jnu_prev(1:4) = 0.d0
  anu_curr      = 0.d0
  snu_curr(1:4) = 0.d0
  jnu_curr(1:4) = 0.d0
  if(camera_catch_doppler_line) then
     if(lines_profile.eq.1) lines_ray_lorentz_delta(1) = 0.d0
     ln_anu_prev = 0.d0
     ln_jnu_prev = 0.d0
     ln_anu_curr = 0.d0
     ln_jnu_curr = 0.d0
     sources_local_doppler_prev = 0.d0
     sources_local_turb_prev = 0.d0
     sources_local_temp_prev = 0.d0
     sources_local_line_nup_prev(:) = 0.d0
     sources_local_line_ndown_prev(:) = 0.d0
     sources_local_doppler_curr = 0.d0
     sources_local_turb_curr = 0.d0
     sources_local_temp_curr = 0.d0
     sources_local_line_nup_curr(:) = 0.d0
     sources_local_line_ndown_curr(:) = 0.d0
     sources_local_doppler_end = 0.d0
     sources_local_turb_end = 0.d0
     sources_local_temp_end = 0.d0
     sources_local_line_nup_end(:) = 0.d0
     sources_local_line_ndown_end(:) = 0.d0
  endif
  !
  ! Check the dust scattering
  !
  if((scattering_mode.ge.1).and.(debug_check_all.eq.1)) then
     if(scattering_mode.eq.1) then
        !
        ! Isotropic scattering mode
        !
        if(mcscat_nrdirs.ne.1) then
           if(mcscat_nrdirs.eq.0) then
              write(stdo,*) 'ERROR: For isotropic scattering mode we must have'
              write(stdo,*) '       the scattering source function computed.'
              stop
           else
              write(stdo,*) 'ERROR: For isotropic scattering mode we need not'
              write(stdo,*) '       (and should not) use multiple directions.'
              stop
           endif
        endif
     elseif(scattering_mode.ge.2) then
        !
        ! Non-isotropic scattering mode. 
        !
        ! Check if this mode is allowed...
        !
        if(igrid_mirror.ne.0) then
           write(stdo,*) 'ERROR: If mirror symmetry is switched on (which is'
           write(stdo,*) '       automatically done if the theta coordinates'
           write(stdo,*) '       are all <=pi/2 and the last theta =pi/2)'
           write(stdo,*) '       then non-isotropic scattering is not (yet)'
           write(stdo,*) '       available.'
           stop
        endif
        if(amr_dim.eq.1) then
           if((igrid_coord.ge.100).and.(igrid_coord.lt.200)) then
              write(stdo,*) 'ERROR: Non-isotropic scattering in spherical coordinates'
              write(stdo,*) '       is (for now) only available in 2-D or 3-D.'
              stop
           endif
        endif
        !
        ! Check if the directions are
        ! set properly and that our current direction is equal to that
        ! of the monte carlo pre-computed source function.
        ! Note: Use mcscat_current_dir to select among the pre-computed
        !       discrete directions. 
        !
        if(mcscat_current_dir.gt.mcscat_nrdirs) stop 3012
        if(.not.allocated(mcscat_dirs)) stop 3013
        if((abs(mcscat_dirs(1,mcscat_current_dir)-dx).gt.1d-6).or.     &
           (abs(mcscat_dirs(2,mcscat_current_dir)-dy).gt.1d-6).or.     &
           (abs(mcscat_dirs(3,mcscat_current_dir)-dz).gt.1d-6)) then
           write(stdo,*) 'ERROR in camera module: attempting to use'
           write(stdo,*) '      scattering source for a direction that'
           write(stdo,*) '      is not the direction of the selected '
           write(stdo,*) '      precomputed scattering source function.'
           stop
        endif
     endif
     !
     ! General checks for scattering
     !
     if(.not.allocated(mcscat_scatsrc_iquv)) stop 3005
     if(camera_mcscat_monochromatic) then
        !
        ! Scattering is done one frequency at a time, so the scattering
        ! source function has only one bin in frequency space.
        !
        ! Check that inu1.eq.inu0, because if not, then this method cannot
        ! work properly.
        !
        if(inu0.ne.inu1) then
           write(stdo,*) 'INTERNAL ERROR in ray-tracing with scattering:'
           write(stdo,*) '      If you use monochromatic scattering source '
           write(stdo,*) '      function, then you can ray trace only one'
           write(stdo,*) '      frequency at a time. However, I obtained'
           write(stdo,*) '      inu0=',inu0,' and inu1=',inu1
           stop
        endif
        !
        ! Check that mc_nrfreq.eq.1
        !
        if(mc_nrfreq.ne.1) then
           write(stdo,*) 'INTERNAL ERROR in ray-tracing with scattering:'
           write(stdo,*) '      mc_nrfreq.ne.1 while the monochromatic'
           write(stdo,*) '      style of scattering Monte Carlo is used.'
           stop
        endif
        !
     else
        !
        ! Scattering is done spectrally dispersed, i.e. the scattering 
        ! source function has been computed for all camera frequencies
        ! beforehand and stored for all these frequencies in presumably
        ! a very large array. This method is presumably not so useful
        ! for large models, because it would require too much memory
        ! space. But it may be faster than the frequency-by-frequency
        ! method (i.e. the monochromatic method, see above).
        !
        if(mc_nrfreq.ne.camera_nrfreq) then
           write(stdo,*) 'ERROR in camera module when using scattering: '
           write(stdo,*) '      the frequency grid of the camera is not'
           write(stdo,*) '      equal to that of the montecarlo...' 
           stop
        endif
        do inu=1,camera_nrfreq
           if(camera_frequencies(inu).ne.mc_frequencies(inu)) then
              write(stdo,*) 'ERROR in camera module when using scattering: '
              write(stdo,*) '      the frequency grid of the camera is not'
              write(stdo,*) '      equal to that of the montecarlo...' 
              stop
           endif
        enddo
     endif
  endif
  !
  ! Set starting value of celldxmin, i.e. the size of the smallest cell
  ! we will pass through. Note that for cartesian coordinates, since cell 
  ! sizes will then always be cubes of the base size times (1/2)^level
  ! we can use just the deepest level to compute celldxmin.
  !
  ! NOTE: In the AMR module we now changed the level-numbering: Now
  !       the base grid level is level=0 (used to be 1). Hence we must
  !       now set deepestlevel = 0 here, and the multiplication factor
  !       is now (1/2)^level instead of (1/2)^(level-1).
  !
  celldxmin     = 1d99
  deepestlevel  = 0
  !
  ! Set the starting point and the direction
  !
  ray_cart_x    = x
  ray_cart_y    = y
  ray_cart_z    = z
  ray_cart_dirx = dx
  ray_cart_diry = dy
  ray_cart_dirz = dz
  !
  ! If mirror symmetry is switched on, then we must assure that 
  ! z is above the midplane
  !
  if(amrray_mirror_equator) then
     if(ray_cart_z.eq.0.d0) then
        ray_cart_dirz = abs(ray_cart_dirz)
     elseif(ray_cart_z.lt.0.d0) then
        ray_cart_z    = -ray_cart_z
        ray_cart_dirz = -ray_cart_dirz
     endif
  endif
  !
  ! Put the distance from the starting point to the observer here
  ! If observer at infinity, simply put distance=1d99
  !
  ray_dsend     = distance 
  !
  ! Check if we start inside or outside the domain
  !
  if(igrid_type.lt.100) then 
     !
     ! We use a regular or AMR grid
     !
     if(igrid_coord.lt.100) then
        !
        ! We use cartesian coordinates
        !
        if(amr_tree_present) then
           !
           ! We use the AMR tree
           !
           call amr_findcell(x,y,z,a)
           if(associated(a)) then
              ray_index     = a%leafindex
              ray_indexnext = 0
              amrray_cell   => a
           else
              ray_index     = 0
              ray_indexnext = 0
              nullify(amrray_cell)
           endif
        else
           !
           ! We have a regular grid
           !
           call amr_findbasecell(x,y,z,ixx,iyy,izz)
           if(ixx.gt.0) then
              ray_index      = ixx+((iyy-1)+(izz-1)*amr_grid_ny)*amr_grid_nx
              ray_indexnext  = 0
              amrray_ix_curr = ixx
              amrray_iy_curr = iyy
              amrray_iz_curr = izz
           else
              ray_index      = 0
              ray_indexnext  = 0
              amrray_ix_curr = -1
              amrray_iy_curr = -1
              amrray_iz_curr = -1
           endif
        endif
        !
     elseif(igrid_coord.lt.200) then
        !
        ! We use spherical coordinates
        !
        call amr_xyz_to_rthphi(ray_cart_x,ray_cart_y,ray_cart_z,r,theta,phi)
        if(amr_tree_present) then
           !
           ! We use the AMR tree
           !
           call amr_findcell(r,theta,phi,a)
           if(associated(a)) then
              ray_index     = a%leafindex
              ray_indexnext = 0
              amrray_cell   => a
           else
              ray_index     = 0
              ray_indexnext = 0
              nullify(amrray_cell)
           endif
        else
           !
           ! We have a regular grid
           !
           call amr_findbasecell(r,theta,phi,ixx,iyy,izz)
           if(ixx.gt.0) then
              ray_index      = ixx+((iyy-1)+(izz-1)*amr_grid_ny)*amr_grid_nx
              ray_indexnext  = 0
              amrray_ix_curr = ixx
              amrray_iy_curr = iyy
              amrray_iz_curr = izz
           else
              ray_index      = 0
              ray_indexnext  = 0
              amrray_ix_curr = -1
              amrray_iy_curr = -1
              amrray_iz_curr = -1
           endif
        endif
!        write(stdo,*) 'FINDING CELL NOT YET READY FOR SPHERICAL COORDINATES'
!        stop
        !
     else
        write(stdo,*) 'ERROR: Cylindrical coordinates not yet implemented'
        stop
     endif
  else
     write(stdo,*) 'SORRY: Delaunay or Voronoi grids not yet implemented'
     stop
  endif
  !
  ! Hoist per-ray direction invariants and specialized stepper dispatch flags
  !
  has_sph_c      = allocated(amrray_spheres_sphidx)
  skip_ptr_c     = (.not.camera_secondorder).and.(sources_cache_active.or.sources_cache_2daniso)
  is_cart_reg_c  = (igrid_type.lt.100).and.(igrid_coord.lt.100).and.(.not.amr_tree_present).and.(.not.amrray_selfcheck)
  is_cart_flat_c = (igrid_type.lt.100).and.(igrid_coord.lt.100).and.amr_tree_present.and.amrray_leaf_flat_ready.and.(.not.amrray_selfcheck)
  is_spher_2d_c  = (igrid_type.lt.100).and.(igrid_coord.ge.100).and.(igrid_coord.lt.200).and. &
                   (.not.amr_tree_present).and.(.not.amrray_selfcheck).and.(amr_ydim.ne.0).and.(amr_zdim.eq.0)
  is_spher_3d_c  = (igrid_type.lt.100).and.(igrid_coord.ge.100).and.(igrid_coord.lt.200).and. &
                   (.not.amr_tree_present).and.(.not.amrray_selfcheck).and.(amr_ydim.ne.0).and.(amr_zdim.ne.0)
  use_maxda_c    = (camera_maxdphi.gt.0.d0).and.(camera_secondorder.or.dust_2daniso)
  if(igrid_coord.lt.100) then
     if(ray_cart_dirx.ne.0.d0) then; invdx_r = 1.d0 / ray_cart_dirx; else; invdx_r = 0.d0; endif
     if(ray_cart_diry.ne.0.d0) then; invdy_r = 1.d0 / ray_cart_diry; else; invdy_r = 0.d0; endif
     if(ray_cart_dirz.ne.0.d0) then; invdz_r = 1.d0 / ray_cart_dirz; else; invdz_r = 0.d0; endif
     dxy2_r = 0.d0; dz2_r = 0.d0
  else
     invdx_r = 0.d0; invdy_r = 0.d0; invdz_r = 0.d0
     dxy2_r = ray_cart_dirx*ray_cart_dirx + ray_cart_diry*ray_cart_diry
     dz2_r  = ray_cart_dirz*ray_cart_dirz
  endif
  can_c_1st_sph2d = is_spher_2d_c .and. use_cache .and. (camera_tracemode.eq.1) .and.       &
                    (.not.camera_stokesvector) .and. (.not.has_sph_c) .and.                 &
                    (.not.allocated(amrray_spheres_r)) .and. (.not.use_maxda_c) .and.       &
                    (alignment_mode.eq.0) .and. (incl_thermbc.eq.0) .and.                   &
                    (debug_check_all.eq.0) .and. (sources_cache_nst.eq.1) .and.             &
                    allocated(amrray_finegrid_rsq) .and. allocated(amrray_finegrid_th) .and.&
                    allocated(cam_sph_topq) .and. allocated(cam_sph_rc)
  can_c_2nd_sph2d = is_spher_2d_c .and. use_vmulti .and. (camera_tracemode.eq.1) .and.      &
                    (.not.camera_stokesvector) .and. (.not.camera_catch_doppler_line) .and. &
                    (.not.sources_vertex_cont_zero) .and. (.not.has_sph_c) .and.            &
                    (.not.allocated(amrray_spheres_r)) .and. (amr_xdim.eq.1) .and.          &
                    (amr_ydim.eq.1) .and. (amr_zdim.eq.0) .and. (incl_thermbc.eq.0) .and.   &
                    (debug_check_all.eq.0) .and. (sources_vertex_multi_nst.eq.1) .and.      &
                    allocated(amrray_finegrid_rsq) .and. allocated(amrray_finegrid_th) .and.&
                    allocated(cam_sph_topq) .and. allocated(cam_sph_rc)
  if(can_c_1st_sph2d .or. can_c_2nd_sph2d) then
     mirror_c = merge(1_c_int, 0_c_int, amrray_mirror_equator)
     do_cdx_c = merge(1_c_int, 0_c_int, do_celldxmin)
     rin2_c   = amr_grid_xi(1,1)**2
     cav_dx_c = camera_spher_cavity_relres * amr_grid_xi(1,1)
     ijnu_c2  = merge(1_c_int, 0_c_int, sources_interpol_jnu)
     maxda_c  = merge(camera_maxdphi, 0.d0, use_maxda_c)
     nojnu0_c = merge(1_c_int, 0_c_int, (incl_stellarsrc.eq.0).and.(.not.rt_incl_userdef_srcalp).and. &
                                        (scattering_mode.eq.0).and.(.not.rt_incl_lines))
  endif
  !
  ! Now trace
  !
  arrived = .false.
  do while(.not.arrived)
     !
     ! Fused C/AVX2 full-ray multi-wavelength 2D regular spherical fast paths
     !
     if(can_c_1st_sph2d .and. (ray_index.gt.0)) then
        if(amrray_ix_curr.le.0) call amr_regular_get_ixyz(ray_index, amrray_ix_curr, amrray_iy_curr, amrray_iz_curr)
        ix_c = int(amrray_ix_curr, c_int)
        iy_c = int(amrray_iy_curr, c_int)
        ic_c = int(ray_index, c_int)
        st_c = radmc_cam_ray_1st_mlam_spher2d_avx2( &
             int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), int(nf_c,c_int), &
             mirror_c, do_cdx_c, thresh_val, camera_refine_criterion, rin2_c, cav_dx_c, &
             amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), cam_sph_topq, &
             cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp, &
             sources_cache_alp, sources_cache_alpmax, sources_cache_src, &
             ray_cart_x, ray_cart_y, ray_cart_z, &
             ray_cart_dirx, ray_cart_diry, ray_cart_dirz, dxy2_r, dz2_r, &
             ray_dsend, celldxmin, ix_c, iy_c, ic_c, intensity(inu0,1))
        amrray_ix_curr = int(ix_c); amrray_iy_curr = int(iy_c); ray_index = int(ic_c)
        if(st_c.eq.5_c_int) return
        if((st_c.eq.2_c_int).or.(st_c.eq.6_c_int)) then
           arrived = .true.
           exit
        endif
        cycle
     elseif(can_c_2nd_sph2d .and. (ray_index.gt.0)) then
        if(amrray_ix_curr.le.0) call amr_regular_get_ixyz(ray_index, amrray_ix_curr, amrray_iy_curr, amrray_iz_curr)
        ix_c = int(amrray_ix_curr, c_int)
        iy_c = int(amrray_iy_curr, c_int)
        ic_c = int(ray_index, c_int)
        if(need_jnu_m) then
           st_c = radmc_cam_ray_2nd_mlam_spher2d_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), int(nf_c,c_int), &
                mirror_c, ijnu_c2, do_cdx_c, nojnu0_c, &
                maxda_c, thresh_val, camera_refine_criterion, rin2_c, cav_dx_c, &
                amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), cam_sph_topq, &
                amr_finegrid_xi(1,1,0), amr_finegrid_invdxi(1,1,0), &
                amr_finegrid_xi(1,2,0), amr_finegrid_invdxi(1,2,0), &
                cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp, &
                sources_vertex_anu_m(1,1), sources_vertex_snu_m(1,1,1), sources_vertex_anumax(1), &
                ray_cart_x, ray_cart_y, ray_cart_z, &
                ray_cart_dirx, ray_cart_diry, ray_cart_dirz, dxy2_r, dz2_r, &
                ray_dsend, celldxmin, &
                anu_m(1,ic_m), snu_m(1,1,ic_m), jnu_m(1,1,ic_m), amax_m(ic_m), &
                ix_c, iy_c, ic_c, intensity(inu0,1))
        else
           st_c = radmc_cam_ray_2nd_mlam_spher2d_avx2( &
                int(amr_grid_nx,c_int), int(amr_grid_ny,c_int), int(nf_c,c_int), &
                mirror_c, ijnu_c2, do_cdx_c, nojnu0_c, &
                maxda_c, thresh_val, camera_refine_criterion, rin2_c, cav_dx_c, &
                amrray_finegrid_rsq(1,0), amrray_finegrid_th(1,1,0), cam_sph_topq, &
                amr_finegrid_xi(1,1,0), amr_finegrid_invdxi(1,1,0), &
                amr_finegrid_xi(1,2,0), amr_finegrid_invdxi(1,2,0), &
                cam_sph_rc, cam_sph_dumr, cam_sph_tht, cam_sph_thp, &
                sources_vertex_anu_m(1,1), sources_vertex_snu_m(1,1,1), sources_vertex_anumax(1), &
                ray_cart_x, ray_cart_y, ray_cart_z, &
                ray_cart_dirx, ray_cart_diry, ray_cart_dirz, dxy2_r, dz2_r, &
                ray_dsend, celldxmin, &
                anu_m(1,ic_m), snu_m(1,1,ic_m), snu_m(1,1,ic_m), amax_m(ic_m), &
                ix_c, iy_c, ic_c, intensity(inu0,1))
        endif
        amrray_ix_curr = int(ix_c); amrray_iy_curr = int(iy_c); ray_index = int(ic_c)
        if(st_c.eq.5_c_int) return
        if((st_c.eq.2_c_int).or.(st_c.eq.6_c_int)) then
           arrived = .true.
           exit
        endif
        cycle
     endif
     !
     ! Back up the current position
     !
     ray_prev_x     = ray_cart_x
     ray_prev_y     = ray_cart_y
     ray_prev_z     = ray_cart_z
     !
     ! Find new position
     !
     if(igrid_type.lt.100) then 
        !
        ! We use a regular or AMR grid
        !
        if(igrid_coord.lt.100) then
           !
           ! We use cartesian coordinates
           !
           if(is_cart_reg_c .and. (ray_index.gt.0)) then
              if(has_sph_c) then
                 no_sph_c = (amrray_spheres_sphidx(ray_index).eq.0)
              else
                 no_sph_c = .true.
              endif
              if(no_sph_c) then
                 call amrray_step_cart_reg(ray_dsend,ray_cart_x,ray_cart_y,ray_cart_z, &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,                        &
                      invdx_r,invdy_r,invdz_r,ray_index,ray_indexnext,ray_ds,arrived)
                 if(ray_indexnext.gt.0) then
                    levelnext = 0
                 else
                    levelnext = -1
                 endif
              else
                 call amrray_find_next_location_cart(ray_dsend,            &
                      ray_cart_x,ray_cart_y,ray_cart_z,                    &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                      ray_index,ray_indexnext,ray_ds,arrived,              &
                      levelnext=levelnext,skip_ptr=skip_ptr_c)
              endif
           elseif(is_cart_flat_c .and. (ray_index.gt.0) .and. (ray_index.le.amrray_leaf_nmax)) then
              if(has_sph_c) then
                 no_sph_c = (amrray_spheres_sphidx(ray_index).eq.0)
              else
                 no_sph_c = .true.
              endif
              if(no_sph_c) then
                 call amrray_step_cart_amr_flat(ray_dsend,ray_cart_x,ray_cart_y,ray_cart_z, &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,                             &
                      invdx_r,invdy_r,invdz_r,ray_index,ray_indexnext,ray_ds,arrived,        &
                      skip_ptr_c,levelnext)
              else
                 call amrray_find_next_location_cart(ray_dsend,            &
                      ray_cart_x,ray_cart_y,ray_cart_z,                    &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                      ray_index,ray_indexnext,ray_ds,arrived,              &
                      levelnext=levelnext,skip_ptr=skip_ptr_c)
              endif
           else
              call amrray_find_next_location_cart(ray_dsend,            &
                   ray_cart_x,ray_cart_y,ray_cart_z,                    &
                   ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                   ray_index,ray_indexnext,ray_ds,arrived,              &
                   levelnext=levelnext,skip_ptr=skip_ptr_c)
           endif
           !
           ! Check if this cell is the smallest so far
           !
           if(do_celldxmin) then
              if(levelnext.gt.deepestlevel) then
                 deepestlevel = levelnext
                 if(do_early_abort) then
                    celldxmin = dx_base / dble(ishft(1,deepestlevel))
                    if(thresh_val.gt.celldxmin*camera_refine_criterion) return
                 endif
              elseif(do_early_abort.and.(ray_indexnext.gt.0)) then
                 celldxmin = dx_base / dble(ishft(1,deepestlevel))
                 if(thresh_val.gt.celldxmin*camera_refine_criterion) return
              endif
           endif
           !
           ! If we went through one of the boundaries of the
           ! domain, we might need to implement the thermal
           ! boundary, if present
           !
           if(incl_thermbc.ne.0) then
              if((ray_index.eq.0).and.(ray_indexnext.ne.0)) then
                 !
                 ! First determine which boundary we just went
                 ! through 
                 !
                 if(amrray_icross.ge.0) stop 3902  ! Self-consistency check
                 if(amrray_icross.eq.-1) then
                    bc_idir = 1
                    bc_ilr  = 1
                 elseif(amrray_icross.eq.-2) then
                    bc_idir = 1
                    bc_ilr  = 2
                 elseif(amrray_icross.eq.-3) then
                    bc_idir = 2
                    bc_ilr  = 1
                 elseif(amrray_icross.eq.-4) then
                    bc_idir = 2
                    bc_ilr  = 2
                 elseif(amrray_icross.eq.-5) then
                    bc_idir = 3
                    bc_ilr  = 1
                 elseif(amrray_icross.eq.-6) then
                    bc_idir = 3
                    bc_ilr  = 2
                 else
                    stop 4944
                 endif
                 !
                 ! Now set the intensity to the thermal
                 ! emission of the boundary, if the
                 ! thermal boundary is switched on
                 !
                 if(thermal_bc_active(bc_ilr,bc_idir)) then
                    do inu=1,camera_nrfreq
                       intensity(inu,1) = bplanck(thermal_bc_temp(bc_ilr,bc_idir), &
                                                camera_frequencies(inu))
                    enddo
                    intensity(:,2) = 0.d0
                    intensity(:,3) = 0.d0
                    intensity(:,4) = 0.d0
                 endif
              endif
           endif
           !
        elseif(igrid_coord.lt.200) then
           !
           ! We use spherical coordinates
           !
           if(is_spher_2d_c .and. (ray_index.gt.0)) then
              if(has_sph_c) then
                 no_sph_c = (amrray_spheres_sphidx(ray_index).eq.0)
              else
                 no_sph_c = .true.
              endif
              if(no_sph_c) then
                 call amrray_step_spher_2d_reg(ray_dsend,ray_cart_x,ray_cart_y,ray_cart_z, &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,dxy2_r,dz2_r,              &
                      ray_index,ray_indexnext,ray_ds,arrived,use_maxda_c,camera_maxdphi)
              elseif(.not.use_maxda_c) then
                 call amrray_find_next_location_spher(ray_dsend,           &
                      ray_cart_x,ray_cart_y,ray_cart_z,                    &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                      ray_index,ray_indexnext,ray_ds,arrived)
              else
                 call amrray_find_next_location_spher(ray_dsend,           &
                      ray_cart_x,ray_cart_y,ray_cart_z,                    &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                      ray_index,ray_indexnext,ray_ds,arrived,              &
                      maxdeltasina=camera_maxdphi)
              endif
           elseif(is_spher_3d_c .and. (ray_index.gt.0)) then
              if(has_sph_c) then
                 no_sph_c = (amrray_spheres_sphidx(ray_index).eq.0)
              else
                 no_sph_c = .true.
              endif
              if(no_sph_c) then
                 call amrray_step_spher_3d_reg(ray_dsend,ray_cart_x,ray_cart_y,ray_cart_z, &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,dxy2_r,dz2_r,              &
                      ray_index,ray_indexnext,ray_ds,arrived,use_maxda_c,camera_maxdphi)
              elseif(.not.use_maxda_c) then
                 call amrray_find_next_location_spher(ray_dsend,           &
                      ray_cart_x,ray_cart_y,ray_cart_z,                    &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                      ray_index,ray_indexnext,ray_ds,arrived)
              else
                 call amrray_find_next_location_spher(ray_dsend,           &
                      ray_cart_x,ray_cart_y,ray_cart_z,                    &
                      ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                      ray_index,ray_indexnext,ray_ds,arrived,              &
                      maxdeltasina=camera_maxdphi)
              endif
           elseif(.not.use_maxda_c) then
              call amrray_find_next_location_spher(ray_dsend,           &
                   ray_cart_x,ray_cart_y,ray_cart_z,                    &
                   ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                   ray_index,ray_indexnext,ray_ds,arrived)
           else
              call amrray_find_next_location_spher(ray_dsend,           &
                   ray_cart_x,ray_cart_y,ray_cart_z,                    &
                   ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                   ray_index,ray_indexnext,ray_ds,arrived,              &
                   maxdeltasina=camera_maxdphi)
           endif
           !
           ! Check if this cell is the smallest so far. However, this is far
           ! more subtle than for the Cartesian case where all cells are
           ! forced to be precisely cubic. Here, for spherical coordinates,
           ! we can have very flattened cells. For instance, near the inner
           ! rim of the coordinate system we may have very much refinement
           ! in R (apart from AMR!), so the cells are nearly like sheats
           ! perpendicular to radially outward rays. Or near the midplane
           ! we could have strong refinement for some other reason.
           ! So we must take projection into account.
           !
           ! Note: We approximate sin(theta)=theta for theta<pi/2
           !       and pi-theta for theta>pi/2
           !
           if(do_celldxmin) then
           if(ray_indexnext.gt.0) then
              if(amr_tree_present) then
                 !
                 ! We get our information about the cell dimensions 
                 ! from the AMR tree
                 !
                 if(associated(amrray_nextcell)) then
                    b => amrray_nextcell
                 else
                    b => amr_index_to_leaf(ray_indexnext)%link
                 endif
                 if(.not.associated(b)) stop 7130
                 !
                 ! Get the cell walls and centers
                 !
                 do iddr=1,3
                    bxc(iddr)   = amr_finegrid_xc(b%ixyzf(iddr),iddr,b%level)
                    bxi(1,iddr) = amr_finegrid_xi(b%ixyzf(iddr),iddr,b%level)
                    bxi(2,iddr) = amr_finegrid_xi(b%ixyzf(iddr)+1,iddr,b%level)
                 enddo
              else
                 !
                 ! We get our information about the cell dimensions
                 ! from the regular grid (reuse amrray_ix_next from step routine)
                 !
                 if(amrray_ix_next.le.0) then
                    call amr_regular_get_ixyz(ray_indexnext,amrray_ix_next,amrray_iy_next,amrray_iz_next)
                 endif
                 if(amrray_ix_next.le.0) stop 7130
                 bxc(1)   = amr_finegrid_xc(amrray_ix_next,1,0)
                 bxc(2)   = amr_finegrid_xc(amrray_iy_next,2,0)
                 bxc(3)   = amr_finegrid_xc(amrray_iz_next,3,0)
                 bxi(1,1) = amr_finegrid_xi(amrray_ix_next,1,0)
                 bxi(2,1) = amr_finegrid_xi(amrray_ix_next+1,1,0)
                 bxi(1,2) = amr_finegrid_xi(amrray_iy_next,2,0)
                 bxi(2,2) = amr_finegrid_xi(amrray_iy_next+1,2,0)
                 bxi(1,3) = amr_finegrid_xi(amrray_iz_next,3,0)
                 bxi(2,3) = amr_finegrid_xi(amrray_iz_next+1,3,0)
              endif
              !
              ! The smallest size in R direction
              !
              dumr = bxi(2,1) - bxi(1,1)
              dumr = max(dumr,bxc(1)*camera_min_drr)
              !
              ! The smallest size in Theta direction
              !
              dumt = (bxi(2,2) - bxi(1,2))
              dumt = bxc(1)*max(min(dumt,camera_max_dangle),camera_min_dangle)
              !
              ! The smallest size in Phi direction
              !
              if(bxc(2).lt.1.d0) then
                 dumm = bxc(2)
              elseif(pi-bxc(2).lt.1.d0) then
                 dumm = pi-bxc(2)
              else
                 dumm = 1.d0
              endif
              dump = dumm*abs(bxi(2,2) - bxi(1,2))
              dump = bxc(1)*max(min(dump,camera_max_dangle),camera_min_dangle)
              !
              ! Compute the projections of the direction on the coordinate
              ! vector
              !
              r     = sqrt(ray_cart_x**2+ray_cart_y**2+ray_cart_z**2)
              proj  = abs( ray_cart_dirx*ray_cart_x +  &
                           ray_cart_diry*ray_cart_y +  &
                           ray_cart_dirz*ray_cart_z ) / r
!              proj = max(proj,camera_min_aspectratio)
              dummy = abs(ray_cart_dirz)
              celldxmin = min(celldxmin,max(dumr, &
                   min(dumt,dump,(dummy*dumt+(1.d0-dummy)*dump)*proj)))
           else
              !
              ! Check if the ray passes within the central hole of
              ! the coordinate system. 
              !
              dummy = ray_cart_dirx*ray_cart_x +  &
                      ray_cart_diry*ray_cart_y +  &
                      ray_cart_dirz*ray_cart_z 
              dumx  = ray_cart_x - dummy*ray_cart_dirx
              dumy  = ray_cart_y - dummy*ray_cart_diry
              dumz  = ray_cart_z - dummy*ray_cart_dirz
              dumr  = dumx**2+dumy**2+dumz**2
              if(dumr.le.amr_grid_xi(1,1)**2) then
                 celldxmin = min(celldxmin,                            &
                      camera_spher_cavity_relres * amr_grid_xi(1,1) )
              endif
           endif
           if(do_early_abort) then
              if(thresh_val.gt.celldxmin*camera_refine_criterion) return
           endif
           endif
           !
        else
           write(stdo,*) 'ERROR: Cylindrical coordinates not yet implemented'
           stop
        endif
        !
        ! Set local istar_loc for finite-size stars (thread-safe)
        !
        istar_loc = amrray_ispherehit
        !   
     else
        write(stdo,*) 'SORRY: Delaunay or Voronoi grids not yet implemented'
        stop
     endif
     !
     ! Path length ray_ds is already computed by amrray_find_next_location_*
     !
     if(debug_check_all.eq.1) then
        if(ray_index.gt.nrcellsmax) stop 6271
     endif
     !
     ! Check if we are/were in a star
     !
     if(istar_loc.le.0) then
        !
        ! Normal situation: we are not inside a star (istar=0), or we will
        ! hit the star but are not inside the star yet (istar<0).
        !
        ! Decide whether we do 1st order or 2nd order integration
        !
        if(camera_secondorder) then
           !
           ! Second order integration. Corner-based (=vertex-based) scheme.
           ! Here the continuum sources have all been pre-calculated on
           ! the cell corners. For the lines: they are also pre-calculated
           ! unless the camera_catch_doppler_line==.true., because in
           ! that case the line stuff may have to be done locally at smaller
           ! steps. 
           !
           ! Switch between integration of radiation field and 
           ! integration of the opacity.
           !
           if(camera_catch_doppler_line.and.(lines_profile.eq.1)) lorentz_prev = lines_ray_lorentz_delta(1)
           if(use_vmulti.and.(camera_tracemode.eq.1)) then
              !
              ! Batched multi-wavelength 2nd-order & Doppler-catching integration:
              ! ping-pong buffers avoid per-step copies, and per-chunk Taylor/optically-thick
              ! dispatch eliminates vector exp() on optically-thin and optically-thick channels.
              !
              itmp_m = ip_m; ip_m = ic_m; ic_m = itmp_m
              if(camera_catch_doppler_line) then
                 sources_local_doppler_prev       = sources_local_doppler_curr
                 sources_local_turb_prev          = sources_local_turb_curr
                 sources_local_temp_prev          = sources_local_temp_curr
                 sources_local_line_nup_prev(:)   = sources_local_line_nup_curr(:)
                 sources_local_line_ndown_prev(:) = sources_local_line_ndown_curr(:)
              endif
              !
              ! Fused zero-spill C/AVX2 2nd-order vertex interpolation + RT fast path
              ! (supports BOTH sources_interpol_jnu=.true. and .false.)
              !
              if((.not.camera_catch_doppler_line) .and. (.not.camera_stokesvector) .and. &
                 (igrid_type.lt.100) .and. (igrid_coord.lt.200) .and. &
                 (.not.sources_vertex_cont_zero)) then
                 block
                    integer :: nv_c, ivts_c(1:8), iv1, iv2, iv3, iv4
                    integer(c_int) :: ijnu_c
                    double precision :: ws_c(1:8), w1, w2, w3, w4, vtmp
                    call sources_eval_vertex_weights(ray_cart_x,ray_cart_y,ray_cart_z, &
                         (igrid_coord.ge.100),nv_c,ivts_c,ws_c)
                    if(sources_interpol_jnu) then
                       ijnu_c = 1_c_int
                    else
                       ijnu_c = 0_c_int
                    endif
                    if(nv_c.eq.2) then
                       iv1 = ivts_c(1); iv2 = ivts_c(2)
                       w1  = ws_c(1);   w2  = ws_c(2)
                       amax_m(ic_m) = abs(w1)*sources_vertex_anumax(iv1) + abs(w2)*sources_vertex_anumax(iv2)
                       if(ray_index.eq.0) then
                          if(sources_interpol_jnu) then
                             !$OMP SIMD PRIVATE(k_m,vtmp,ac_s)
                             do k_m=1,nf_c
                                ac_s              = w1*sources_vertex_anu_m(k_m,iv1)   + w2*sources_vertex_anu_m(k_m,iv2)
                                vtmp              = w1*sources_vertex_snu_m(k_m,1,iv1) + w2*sources_vertex_snu_m(k_m,1,iv2)
                                anu_m(k_m,ic_m)   = ac_s
                                jnu_m(k_m,1,ic_m) = vtmp
                                snu_m(k_m,1,ic_m) = vtmp / (ac_s + 1.d-99)
                             enddo
                          else
                             !$OMP SIMD
                             do k_m=1,nf_c
                                snu_m(k_m,1,ic_m) = w1*sources_vertex_snu_m(k_m,1,iv1) + w2*sources_vertex_snu_m(k_m,1,iv2)
                                anu_m(k_m,ic_m)   = w1*sources_vertex_anu_m(k_m,iv1)   + w2*sources_vertex_anu_m(k_m,iv2)
                             enddo
                          endif
                       else
                          half_ds      = 0.5d0 * ray_ds
                          dtau_max_seg = (amax_m(ip_m) + amax_m(ic_m)) * half_ds
                          if((.not.sources_interpol_jnu).and.(dtau_max_seg.eq.0.d0)) then
                             !$OMP SIMD
                             do k_m=1,nf_c
                                snu_m(k_m,1,ic_m) = w1*sources_vertex_snu_m(k_m,1,iv1) + w2*sources_vertex_snu_m(k_m,1,iv2)
                                anu_m(k_m,ic_m)   = 0.d0
                             enddo
                          elseif(sources_interpol_jnu) then
                             call radmc_rt2nd_fused2v_avx2(int(nf_c,c_int), ijnu_c, half_ds, dtau_max_seg, w1, w2, &
                                  sources_vertex_snu_m(1,1,iv1), sources_vertex_snu_m(1,1,iv2), &
                                  sources_vertex_anu_m(1,iv1),   sources_vertex_anu_m(1,iv2), &
                                  snu_m(1,1,ip_m), anu_m(1,ip_m), jnu_m(1,1,ip_m), &
                                  snu_m(1,1,ic_m), anu_m(1,ic_m), jnu_m(1,1,ic_m), &
                                  intensity(inu0,1))
                          else
                             call radmc_rt2nd_fused2v_avx2(int(nf_c,c_int), ijnu_c, half_ds, dtau_max_seg, w1, w2, &
                                  sources_vertex_snu_m(1,1,iv1), sources_vertex_snu_m(1,1,iv2), &
                                  sources_vertex_anu_m(1,iv1),   sources_vertex_anu_m(1,iv2), &
                                  snu_m(1,1,ip_m), anu_m(1,ip_m), snu_m(1,1,ip_m), &
                                  snu_m(1,1,ic_m), anu_m(1,ic_m), snu_m(1,1,ic_m), &
                                  intensity(inu0,1))
                          endif
                       endif
                       goto 2099
                    elseif(nv_c.eq.4) then
                       iv1 = ivts_c(1); iv2 = ivts_c(2); iv3 = ivts_c(3); iv4 = ivts_c(4)
                       w1  = ws_c(1);   w2  = ws_c(2);   w3  = ws_c(3);   w4  = ws_c(4)
                       amax_m(ic_m) = abs(w1)*sources_vertex_anumax(iv1) + abs(w2)*sources_vertex_anumax(iv2) + &
                                      abs(w3)*sources_vertex_anumax(iv3) + abs(w4)*sources_vertex_anumax(iv4)
                       if(ray_index.eq.0) then
                          if(sources_interpol_jnu) then
                             !$OMP SIMD PRIVATE(k_m,vtmp,ac_s)
                             do k_m=1,nf_c
                                ac_s              = w1*sources_vertex_anu_m(k_m,iv1)   + w2*sources_vertex_anu_m(k_m,iv2)   + &
                                                    w3*sources_vertex_anu_m(k_m,iv3)   + w4*sources_vertex_anu_m(k_m,iv4)
                                vtmp              = w1*sources_vertex_snu_m(k_m,1,iv1) + w2*sources_vertex_snu_m(k_m,1,iv2) + &
                                                    w3*sources_vertex_snu_m(k_m,1,iv3) + w4*sources_vertex_snu_m(k_m,1,iv4)
                                anu_m(k_m,ic_m)   = ac_s
                                jnu_m(k_m,1,ic_m) = vtmp
                                snu_m(k_m,1,ic_m) = vtmp / (ac_s + 1.d-99)
                             enddo
                          else
                             !$OMP SIMD
                             do k_m=1,nf_c
                                snu_m(k_m,1,ic_m) = w1*sources_vertex_snu_m(k_m,1,iv1) + w2*sources_vertex_snu_m(k_m,1,iv2) + &
                                                    w3*sources_vertex_snu_m(k_m,1,iv3) + w4*sources_vertex_snu_m(k_m,1,iv4)
                                anu_m(k_m,ic_m)   = w1*sources_vertex_anu_m(k_m,iv1)   + w2*sources_vertex_anu_m(k_m,iv2)   + &
                                                    w3*sources_vertex_anu_m(k_m,iv3)   + w4*sources_vertex_anu_m(k_m,iv4)
                             enddo
                          endif
                       else
                          half_ds      = 0.5d0 * ray_ds
                          dtau_max_seg = (amax_m(ip_m) + amax_m(ic_m)) * half_ds
                          if((.not.sources_interpol_jnu).and.(dtau_max_seg.eq.0.d0)) then
                             !$OMP SIMD
                             do k_m=1,nf_c
                                snu_m(k_m,1,ic_m) = w1*sources_vertex_snu_m(k_m,1,iv1) + w2*sources_vertex_snu_m(k_m,1,iv2) + &
                                                    w3*sources_vertex_snu_m(k_m,1,iv3) + w4*sources_vertex_snu_m(k_m,1,iv4)
                                anu_m(k_m,ic_m)   = 0.d0
                             enddo
                          elseif(sources_interpol_jnu) then
                             call radmc_rt2nd_fused4v_avx2(int(nf_c,c_int), ijnu_c, half_ds, dtau_max_seg, w1, w2, w3, w4, &
                                  sources_vertex_snu_m(1,1,iv1), sources_vertex_snu_m(1,1,iv2), &
                                  sources_vertex_snu_m(1,1,iv3), sources_vertex_snu_m(1,1,iv4), &
                                  sources_vertex_anu_m(1,iv1),   sources_vertex_anu_m(1,iv2), &
                                  sources_vertex_anu_m(1,iv3),   sources_vertex_anu_m(1,iv4), &
                                  snu_m(1,1,ip_m), anu_m(1,ip_m), jnu_m(1,1,ip_m), &
                                  snu_m(1,1,ic_m), anu_m(1,ic_m), jnu_m(1,1,ic_m), &
                                  intensity(inu0,1))
                          else
                             call radmc_rt2nd_fused4v_avx2(int(nf_c,c_int), ijnu_c, half_ds, dtau_max_seg, w1, w2, w3, w4, &
                                  sources_vertex_snu_m(1,1,iv1), sources_vertex_snu_m(1,1,iv2), &
                                  sources_vertex_snu_m(1,1,iv3), sources_vertex_snu_m(1,1,iv4), &
                                  sources_vertex_anu_m(1,iv1),   sources_vertex_anu_m(1,iv2), &
                                  sources_vertex_anu_m(1,iv3),   sources_vertex_anu_m(1,iv4), &
                                  snu_m(1,1,ip_m), anu_m(1,ip_m), snu_m(1,1,ip_m), &
                                  snu_m(1,1,ic_m), anu_m(1,ic_m), snu_m(1,1,ic_m), &
                                  intensity(inu0,1))
                          endif
                       endif
                       goto 2099
                    endif
                 end block
              endif
              !
              if(igrid_type.lt.100) then
                 if(igrid_coord.lt.200) then
                    call sources_find_srcalp_interpol_multi( &
                         ray_cart_x,ray_cart_y,ray_cart_z,   &
                         (igrid_coord.ge.100),nf_c,          &
                         snu_m(:,:,ic_m),anu_m(:,ic_m),camera_stokesvector,amax_m(ic_m))
                 else
                    stop 498
                 endif
              else
                 stop 499
              endif
              !
              if(need_jnu_m.and.(.not.sources_vertex_cont_zero)) then
                 if(sources_interpol_jnu) then
                    if(camera_stokesvector) then
                       do k_m=1,nf_c
                          jnu_m(k_m,1:4,ic_m) = snu_m(k_m,1:4,ic_m)
                          snu_m(k_m,1:4,ic_m) = jnu_m(k_m,1:4,ic_m) / (anu_m(k_m,ic_m) + 1d-99)
                       enddo
                    else
                       !$OMP SIMD
                       do k_m=1,nf_c
                          jnu_m(k_m,1,ic_m) = snu_m(k_m,1,ic_m)
                          snu_m(k_m,1,ic_m) = jnu_m(k_m,1,ic_m) / (anu_m(k_m,ic_m) + 1d-99)
                       enddo
                    endif
                 else
                    if(camera_stokesvector) then
                       do k_m=1,nf_c
                          jnu_m(k_m,1:4,ic_m) = snu_m(k_m,1:4,ic_m) * (anu_m(k_m,ic_m) + 1d-99)
                       enddo
                    else
                       !$OMP SIMD
                       do k_m=1,nf_c
                          jnu_m(k_m,1,ic_m) = snu_m(k_m,1,ic_m) * (anu_m(k_m,ic_m) + 1d-99)
                       enddo
                    endif
                 endif
              endif
              !
              if(ray_index.eq.0) then
                 if(camera_catch_doppler_line) then
                    ln_anu_m(1:nf_c,ic_m) = ln_anu_m(1:nf_c,ip_m)
                    ln_jnu_m(1:nf_c,ic_m) = ln_jnu_m(1:nf_c,ip_m)
                 endif
              else
                 half_ds = 0.5d0 * ray_ds
                 if(camera_catch_doppler_line) then
                    call lines_jnu_anu_from_nup_ndown_multi(sources_vertex_lines_nractivetot, &
                         sources_local_line_nup_curr(:),sources_local_line_ndown_curr(:),     &
                         sources_local_doppler_curr,sources_local_turb_curr,                  &
                         sources_local_temp_curr,nf_c,camera_frequencies(inu0:inu1),          &
                         ln_anu_m(:,ic_m),ln_jnu_m(:,ic_m))
                    !
                    nsteps_m(1:nf_c) = 0
                    any_jump = .false.
                    do ispec=1,lines_nr_species
                       if(active_nrlines(ispec).le.0) cycle
                       temp   = min(sources_local_temp_curr, sources_local_temp_prev)
                       duc    = (min(sources_local_turb_curr, sources_local_turb_prev) + &
                                 sqrt(2*kk*temp/lines_umass(ispec))) / cc
                       margin = duc * lines_widthmargin
                       resol  = duc * camera_catch_doppler_resolution
                       do ilactive=1,active_nrlines(ispec)
                          iline    = active_lines(ilactive,ispec)
                          nu0      = lines_nu0(iline,ispec)
                          nu0_prev = nu0 * (1.d0 + sources_local_doppler_prev)
                          nu0_curr = nu0 * (1.d0 + sources_local_doppler_curr)
                          dnu_j    = abs(nu0_curr - nu0_prev)
                          if(dnu_j.le.0.d0) cycle
                          nu_lo    = min(nu0_prev, nu0_curr)
                          nu_hi    = max(nu0_prev, nu0_curr)
                          do k_m=1,nf_c
                             nu = camera_frequencies(inu0+k_m-1)
                             if((dnu_j.gt.resol*nu).and. &
                                (nu_hi.gt.nu*(1.d0-margin)).and. &
                                (nu_lo.lt.nu*(1.d0+margin))) then
                                nstp = dnu_j / (resol*nu + 1.d-99) + 1.d0
                                if(nstp.gt.10000) then
                                   write(stdo,*) 'ERROR during Doppler-catching of lines:'
                                   write(stdo,*) '      Local line width is so small that '
                                   write(stdo,*) '      I require more than 10000 refinement'
                                   write(stdo,*) '      steps in a single cell! This is'
                                   write(stdo,*) '      suspicious, so I stop.'
                                   write(stdo,*) '      nu       = ',nu
                                   write(stdo,*) '      nu0_line = ',nu0
                                   write(stdo,*) '      du/c     = ',duc
                                   write(stdo,*) '      nstp     = ',nstp
                                   stop
                                endif
                                if(int(nstp).gt.nsteps_m(k_m)) then
                                   nsteps_m(k_m) = int(nstp)
                                   any_jump      = .true.
                                endif
                             endif
                          enddo
                       enddo
                    enddo
                    !
                    if(.not.any_jump) then
                       if(.not.camera_stokesvector) then
                          call radmc_rt2nd_doppcatch_nojump_avx2(int(nf_c,c_int), half_ds, &
                               anu_m(1,ip_m), anu_m(1,ic_m), jnu_m(1,1,ip_m), jnu_m(1,1,ic_m), &
                               ln_anu_m(1,ip_m), ln_anu_m(1,ic_m), ln_jnu_m(1,ip_m), ln_jnu_m(1,ic_m), &
                               intensity(inu0,1))
                       else
                          do k_m=1,nf_c
                             inu     = inu0 + k_m - 1
                             ap      = anu_m(k_m,ip_m) + ln_anu_m(k_m,ip_m)
                             ac      = anu_m(k_m,ic_m) + ln_anu_m(k_m,ic_m)
                             jp(1)   = jnu_m(k_m,1,ip_m) + ln_jnu_m(k_m,ip_m)
                             jc(1)   = jnu_m(k_m,1,ic_m) + ln_jnu_m(k_m,ic_m)
                             jp(2:4) = jnu_m(k_m,2:4,ip_m)
                             jc(2:4) = jnu_m(k_m,2:4,ic_m)
                             sp(1:4) = jp(1:4) / (ap + 1.d-99)
                             sc(1:4) = jc(1:4) / (ac + 1.d-99)
                             dtau1   = (ap + ac) * half_ds
                             theomax(1:4) = (jp(1:4) + jc(1:4)) * half_ds
                             if(dtau1.gt.1.d-6) then
                                xp = exp(-dtau1); e0 = 1.d0 - xp; e1 = dtau1 - e0
                                bx = e1 / dtau1; ax = e0 - bx
                             else
                                ax = 0.5d0*dtau1; bx = 0.5d0*dtau1; xp = 1.d0 - dtau1
                             endif
                             if(dtau1.gt.1e-9) then
                                qdr(1:4) = ax * sp(1:4) + bx * sc(1:4)
                             else
                                qdr(1:4) = theomax(1:4)
                             endif
                             if(qdr(1).gt.theomax(1)) then
                                thscale = theomax(1)/qdr(1)
                                qdr(1:4) = qdr(1:4) * thscale
                             endif
                             qdr(2) = min(qdr(2),theomax(2))
                             qdr(3) = min(qdr(3),theomax(3))
                             qdr(4) = min(qdr(4),theomax(4))
                             intensity(inu,1:4) = xp * intensity(inu,1:4) + qdr(1:4)
                          enddo
                       endif
                    else
                       sources_local_line_nup_end(:)   = sources_local_line_nup_curr(:)
                       sources_local_line_ndown_end(:) = sources_local_line_ndown_curr(:)
                       sources_local_doppler_end       = sources_local_doppler_curr
                       sources_local_turb_end          = sources_local_turb_curr
                       sources_local_temp_end          = sources_local_temp_curr
                       if(lines_profile.eq.1) lorentz_end = lines_ray_lorentz_delta(1)
                       do k_m=1,nf_c
                          inu    = inu0 + k_m - 1
                          nsteps = nsteps_m(k_m)
                          if(nsteps.eq.0) then
                             ap    = anu_m(k_m,ip_m) + ln_anu_m(k_m,ip_m)
                             ac    = anu_m(k_m,ic_m) + ln_anu_m(k_m,ic_m)
                             jp(1) = jnu_m(k_m,1,ip_m) + ln_jnu_m(k_m,ip_m)
                             jc(1) = jnu_m(k_m,1,ic_m) + ln_jnu_m(k_m,ic_m)
                             dtau1 = (ap + ac) * half_ds
                             if(dtau1.gt.1.d-6) then
                                xp = exp(-dtau1); e0 = 1.d0 - xp; e1 = dtau1 - e0
                                bx = e1 / dtau1; ax = e0 - bx
                             else
                                ax = 0.5d0*dtau1; bx = 0.5d0*dtau1; xp = 1.d0 - dtau1
                             endif
                             if(camera_stokesvector) then
                                jp(2:4) = jnu_m(k_m,2:4,ip_m); jc(2:4) = jnu_m(k_m,2:4,ic_m)
                                sp(1:4) = jp(1:4)/(ap+1.d-99); sc(1:4) = jc(1:4)/(ac+1.d-99)
                                theomax(1:4) = (jp(1:4) + jc(1:4)) * half_ds
                                if(dtau1.gt.1e-9) then
                                   qdr(1:4) = ax * sp(1:4) + bx * sc(1:4)
                                else
                                   qdr(1:4) = theomax(1:4)
                                endif
                                if(qdr(1).gt.theomax(1)) then
                                   thscale = theomax(1)/qdr(1)
                                   qdr(1:4) = qdr(1:4) * thscale
                                endif
                                qdr(2) = min(qdr(2),theomax(2))
                                qdr(3) = min(qdr(3),theomax(3))
                                qdr(4) = min(qdr(4),theomax(4))
                                intensity(inu,1:4) = xp * intensity(inu,1:4) + qdr(1:4)
                             else
                                sp(1) = jp(1)/(ap+1.d-99); sc(1) = jc(1)/(ac+1.d-99)
                                theomax(1) = (jp(1) + jc(1)) * half_ds
                                if(dtau1.gt.1e-9) then
                                   qdr(1) = ax * sp(1) + bx * sc(1)
                                else
                                   qdr(1) = theomax(1)
                                endif
                                qdr(1) = min(qdr(1),theomax(1))
                                intensity(inu,1) = xp * intensity(inu,1) + qdr(1)
                             endif
                          else
                             ap    = anu_m(k_m,ip_m) + ln_anu_m(k_m,ip_m)
                             jp(1) = jnu_m(k_m,1,ip_m) + ln_jnu_m(k_m,ip_m)
                             if(camera_stokesvector) then
                                jp(2:4) = jnu_m(k_m,2:4,ip_m)
                                sp(1:4) = jp(1:4) / (ap + 1.d-99)
                             else
                                sp(1)   = jp(1) / (ap + 1.d-99)
                             endif
                             do istep=1,nsteps
                                eps  = (istep*1.d0)/nsteps
                                eps1 = 1.d0 - eps
                                sources_local_line_nup_curr(:)   = eps1*sources_local_line_nup_prev(:)   + eps*sources_local_line_nup_end(:)
                                sources_local_line_ndown_curr(:) = eps1*sources_local_line_ndown_prev(:) + eps*sources_local_line_ndown_end(:)
                                sources_local_doppler_curr       = eps1*sources_local_doppler_prev       + eps*sources_local_doppler_end
                                sources_local_turb_curr          = eps1*sources_local_turb_prev          + eps*sources_local_turb_end
                                sources_local_temp_curr          = eps1*sources_local_temp_prev          + eps*sources_local_temp_end
                                if(lines_profile.eq.1) lines_ray_lorentz_delta(1) = eps1*lorentz_prev + eps*lorentz_end
                                call lines_jnu_anu_from_nup_ndown(sources_vertex_lines_nractivetot, &
                                     sources_local_line_nup_curr(:),sources_local_line_ndown_curr(:), &
                                     sources_local_doppler_curr,sources_local_turb_curr,            &
                                     sources_local_temp_curr,camera_frequencies(inu),               &
                                     ln_anu_curr,ln_jnu_curr)
                                ac    = eps1*anu_m(k_m,ip_m)    + eps*anu_m(k_m,ic_m)    + ln_anu_curr
                                jc(1) = eps1*jnu_m(k_m,1,ip_m)  + eps*jnu_m(k_m,1,ic_m)  + ln_jnu_curr
                                if(camera_stokesvector) then
                                   jc(2:4) = eps1*jnu_m(k_m,2:4,ip_m) + eps*jnu_m(k_m,2:4,ic_m)
                                   sc(1:4) = jc(1:4)/(ac+1.d-99)
                                else
                                   sc(1)   = jc(1)/(ac+1.d-99)
                                endif
                                dtau1 = (ap + ac) * half_ds / nsteps
                                if(dtau1.gt.1.d-6) then
                                   xp = exp(-dtau1); e0 = 1.d0 - xp; e1 = dtau1 - e0
                                   bx = e1 / dtau1; ax = e0 - bx
                                else
                                   ax = 0.5d0*dtau1; bx = 0.5d0*dtau1; xp = 1.d0 - dtau1
                                endif
                                if(camera_stokesvector) then
                                   theomax(1:4) = (jp(1:4) + jc(1:4)) * half_ds / nsteps
                                   if(dtau1.gt.1e-9) then
                                      qdr(1:4) = ax * sp(1:4) + bx * sc(1:4)
                                   else
                                      qdr(1:4) = theomax(1:4)
                                   endif
                                   if(qdr(1).gt.theomax(1)) then
                                      thscale = theomax(1)/qdr(1)
                                      qdr(1:4) = qdr(1:4) * thscale
                                   endif
                                   qdr(2) = min(qdr(2),theomax(2))
                                   qdr(3) = min(qdr(3),theomax(3))
                                   qdr(4) = min(qdr(4),theomax(4))
                                   intensity(inu,1:4) = xp * intensity(inu,1:4) + qdr(1:4)
                                   ap = ac; jp(1:4) = jc(1:4); sp(1:4) = sc(1:4)
                                else
                                   theomax(1) = (jp(1) + jc(1)) * half_ds / nsteps
                                   if(dtau1.gt.1e-9) then
                                      qdr(1) = ax * sp(1) + bx * sc(1)
                                   else
                                      qdr(1) = theomax(1)
                                   endif
                                   qdr(1) = min(qdr(1),theomax(1))
                                   intensity(inu,1) = xp * intensity(inu,1) + qdr(1)
                                   ap = ac; jp(1) = jc(1); sp(1) = sc(1)
                                endif
                             enddo
                          endif
                       enddo
                       sources_local_line_nup_curr(:)   = sources_local_line_nup_end(:)
                       sources_local_line_ndown_curr(:) = sources_local_line_ndown_end(:)
                       sources_local_doppler_curr       = sources_local_doppler_end
                       sources_local_turb_curr          = sources_local_turb_end
                       sources_local_temp_curr          = sources_local_temp_end
                    endif
                 else
                    ! Multi-wavelength normal 2nd-order integration (no Doppler catching)
                    dtau_max_seg = (amax_m(ip_m) + amax_m(ic_m)) * half_ds
                    if(.not.camera_stokesvector) then
                       if((.not.need_jnu_m).and.(dtau_max_seg.eq.0.d0)) then
                          ! Zero opacity at both segment endpoints: intensity is unchanged
                       elseif((.not.need_jnu_m).and.(dtau_max_seg.le.1.d-6)) then
                          !$OMP SIMD PRIVATE(k_m,inu,ap_s,ac_s,sp_s,sc_s,dtau1,tmax_s,qdr_s)
                          do k_m=1,nf_c
                             inu    = inu0 + k_m - 1
                             ap_s   = anu_m(k_m,ip_m)
                             ac_s   = anu_m(k_m,ic_m)
                             sp_s   = snu_m(k_m,1,ip_m)
                             sc_s   = snu_m(k_m,1,ic_m)
                             dtau1  = (ap_s + ac_s) * half_ds
                             tmax_s = (ap_s*sp_s + ac_s*sc_s) * half_ds
                             qdr_s  = merge(0.5d0*dtau1*(sp_s + sc_s), tmax_s, dtau1.gt.1.d-9)
                             qdr_s  = min(qdr_s, tmax_s)
                             intensity(inu,1) = (1.d0 - dtau1) * intensity(inu,1) + qdr_s
                          enddo
                       elseif((.not.need_jnu_m).and.(dtau_max_seg.le.1.d-3)) then
                          !$OMP SIMD PRIVATE(k_m,inu,ap_s,ac_s,sp_s,sc_s,dtau1,tmax_s,bx,ax,xp,qdr_s)
                          do k_m=1,nf_c
                             inu    = inu0 + k_m - 1
                             ap_s   = anu_m(k_m,ip_m)
                             ac_s   = anu_m(k_m,ic_m)
                             sp_s   = snu_m(k_m,1,ip_m)
                             sc_s   = snu_m(k_m,1,ic_m)
                             dtau1  = (ap_s + ac_s) * half_ds
                             tmax_s = (ap_s*sp_s + ac_s*sc_s) * half_ds
                             bx     = dtau1 * (0.5d0 - dtau1*(0.16666666666666666d0 - dtau1*(0.041666666666666664d0 - &
                                      dtau1*(0.0083333333333333332d0 - dtau1*0.0013888888888888889d0))))
                             ax     = dtau1 * (0.5d0 - dtau1*(0.33333333333333331d0 - dtau1*(0.125d0 - &
                                      dtau1*(0.033333333333333333d0 - dtau1*0.0069444444444444441d0))))
                             xp     = 1.d0 - (ax + bx)
                             bx     = merge(bx, 0.5d0*dtau1, dtau1.gt.1.d-6)
                             ax     = merge(ax, 0.5d0*dtau1, dtau1.gt.1.d-6)
                             xp     = merge(xp, 1.d0 - dtau1, dtau1.gt.1.d-6)
                             qdr_s  = merge(ax*sp_s + bx*sc_s, tmax_s, dtau1.gt.1.d-9)
                             qdr_s  = min(qdr_s, tmax_s)
                             intensity(inu,1) = xp * intensity(inu,1) + qdr_s
                          enddo
                       elseif(.not.need_jnu_m) then
                          do k0_m=1,nf_c,16
                             k1_m = min(k0_m+15, nf_c)
                             dtau_blk     = 0.d0
                             dtau_min_blk = 1.d300
                             !$OMP SIMD REDUCTION(max:dtau_blk) REDUCTION(min:dtau_min_blk) PRIVATE(k_m,dtau1)
                             do k_m=k0_m,k1_m
                                dtau1        = anu_m(k_m,ip_m) + anu_m(k_m,ic_m)
                                dtau_blk     = max(dtau_blk, dtau1)
                                dtau_min_blk = min(dtau_min_blk, dtau1)
                             enddo
                             dtau_blk     = dtau_blk     * half_ds
                             dtau_min_blk = dtau_min_blk * half_ds
                             if(dtau_blk.eq.0.d0) then
                                cycle
                             elseif(dtau_blk.le.1.d-6) then
                                !$OMP SIMD PRIVATE(k_m,inu,ap_s,ac_s,sp_s,sc_s,dtau1,tmax_s,qdr_s)
                                do k_m=k0_m,k1_m
                                   inu    = inu0 + k_m - 1
                                   ap_s   = anu_m(k_m,ip_m)
                                   ac_s   = anu_m(k_m,ic_m)
                                   sp_s   = snu_m(k_m,1,ip_m)
                                   sc_s   = snu_m(k_m,1,ic_m)
                                   dtau1  = (ap_s + ac_s) * half_ds
                                   tmax_s = (ap_s*sp_s + ac_s*sc_s) * half_ds
                                   qdr_s  = merge(0.5d0*dtau1*(sp_s + sc_s), tmax_s, dtau1.gt.1.d-9)
                                   qdr_s  = min(qdr_s, tmax_s)
                                   intensity(inu,1) = (1.d0 - dtau1) * intensity(inu,1) + qdr_s
                                enddo
                             elseif(dtau_blk.le.1.d-3) then
                                !$OMP SIMD PRIVATE(k_m,inu,ap_s,ac_s,sp_s,sc_s,dtau1,tmax_s,bx,ax,xp,qdr_s)
                                do k_m=k0_m,k1_m
                                   inu    = inu0 + k_m - 1
                                   ap_s   = anu_m(k_m,ip_m)
                                   ac_s   = anu_m(k_m,ic_m)
                                   sp_s   = snu_m(k_m,1,ip_m)
                                   sc_s   = snu_m(k_m,1,ic_m)
                                   dtau1  = (ap_s + ac_s) * half_ds
                                   tmax_s = (ap_s*sp_s + ac_s*sc_s) * half_ds
                                   bx     = dtau1 * (0.5d0 - dtau1*(0.16666666666666666d0 - dtau1*(0.041666666666666664d0 - &
                                            dtau1*(0.0083333333333333332d0 - dtau1*0.0013888888888888889d0))))
                                   ax     = dtau1 * (0.5d0 - dtau1*(0.33333333333333331d0 - dtau1*(0.125d0 - &
                                            dtau1*(0.033333333333333333d0 - dtau1*0.0069444444444444441d0))))
                                   xp     = 1.d0 - (ax + bx)
                                   bx     = merge(bx, 0.5d0*dtau1, dtau1.gt.1.d-6)
                                   ax     = merge(ax, 0.5d0*dtau1, dtau1.gt.1.d-6)
                                   xp     = merge(xp, 1.d0 - dtau1, dtau1.gt.1.d-6)
                                   qdr_s  = merge(ax*sp_s + bx*sc_s, tmax_s, dtau1.gt.1.d-9)
                                   qdr_s  = min(qdr_s, tmax_s)
                                   intensity(inu,1) = xp * intensity(inu,1) + qdr_s
                                enddo
                             elseif(dtau_min_blk.gt.710.d0) then
                                !$OMP SIMD PRIVATE(k_m,inu,ap_s,ac_s,sp_s,sc_s,dtau1,tmax_s,ax,bx,qdr_s)
                                do k_m=k0_m,k1_m
                                   inu    = inu0 + k_m - 1
                                   ap_s   = anu_m(k_m,ip_m)
                                   ac_s   = anu_m(k_m,ic_m)
                                   sp_s   = snu_m(k_m,1,ip_m)
                                   sc_s   = snu_m(k_m,1,ic_m)
                                   dtau1  = (ap_s + ac_s) * half_ds
                                   tmax_s = (ap_s*sp_s + ac_s*sc_s) * half_ds
                                   bx     = (dtau1 - 1.d0) / dtau1
                                   ax     = 1.d0 - bx
                                   qdr_s  = min(ax*sp_s + bx*sc_s, tmax_s)
                                   intensity(inu,1) = qdr_s
                                enddo
                             else
                                !$OMP SIMD PRIVATE(k_m,inu,ap_s,ac_s,sp_s,sc_s,dtau1,tmax_s,xp,e0,e1,bx,ax,qdr_s)
                                do k_m=k0_m,k1_m
                                   inu    = inu0 + k_m - 1
                                   ap_s   = anu_m(k_m,ip_m)
                                   ac_s   = anu_m(k_m,ic_m)
                                   sp_s   = snu_m(k_m,1,ip_m)
                                   sc_s   = snu_m(k_m,1,ic_m)
                                   dtau1  = (ap_s + ac_s) * half_ds
                                   tmax_s = (ap_s*sp_s + ac_s*sc_s) * half_ds
                                   xp     = exp(-min(dtau1, 709.d0))
                                   e0     = 1.d0 - xp
                                   e1     = dtau1 - e0
                                   bx     = merge(e1 / max(dtau1, 1.d-30), 0.5d0 * dtau1, dtau1.gt.1.d-6)
                                   ax     = merge(e0 - bx,                 0.5d0 * dtau1, dtau1.gt.1.d-6)
                                   xp     = merge(xp,                      1.d0 - dtau1,  dtau1.gt.1.d-6)
                                   qdr_s  = merge(ax*sp_s + bx*sc_s, tmax_s, dtau1.gt.1.d-9)
                                   qdr_s  = min(qdr_s, tmax_s)
                                   intensity(inu,1) = xp * intensity(inu,1) + qdr_s
                                enddo
                             endif
                          enddo
                       else
                          !$OMP SIMD PRIVATE(k_m,inu,dtau1,tmax_s,xp,e0,e1,bx,ax,qdr_s)
                          do k_m=1,nf_c
                             inu    = inu0 + k_m - 1
                             dtau1  = (anu_m(k_m,ip_m) + anu_m(k_m,ic_m)) * half_ds
                             tmax_s = (jnu_m(k_m,1,ip_m) + jnu_m(k_m,1,ic_m)) * half_ds
                             xp     = exp(-min(dtau1, 709.d0))
                             e0     = 1.d0 - xp
                             e1     = dtau1 - e0
                             bx     = merge(e1 / max(dtau1, 1.d-30), 0.5d0 * dtau1, dtau1.gt.1.d-6)
                             ax     = merge(e0 - bx,                 0.5d0 * dtau1, dtau1.gt.1.d-6)
                             xp     = merge(xp,                      1.d0 - dtau1,  dtau1.gt.1.d-6)
                             qdr_s  = merge(ax*snu_m(k_m,1,ip_m) + bx*snu_m(k_m,1,ic_m), tmax_s, dtau1.gt.1.d-9)
                             qdr_s  = min(qdr_s, tmax_s)
                             intensity(inu,1) = xp * intensity(inu,1) + qdr_s
                          enddo
                       endif
                    else
                       do k_m=1,nf_c
                          inu          = inu0 + k_m - 1
                          dtau1        = (anu_m(k_m,ip_m) + anu_m(k_m,ic_m)) * half_ds
                          theomax(1:4) = (jnu_m(k_m,1:4,ip_m) + jnu_m(k_m,1:4,ic_m)) * half_ds
                          if(dtau1.gt.1.d-6) then
                             xp = exp(-dtau1); e0 = 1.d0 - xp; e1 = dtau1 - e0
                             bx = e1 / dtau1; ax = e0 - bx
                          else
                             ax = 0.5d0*dtau1; bx = 0.5d0*dtau1; xp = 1.d0 - dtau1
                          endif
                          if(dtau1.gt.1e-9) then
                             qdr(1:4) = ax * snu_m(k_m,1:4,ip_m) + bx * snu_m(k_m,1:4,ic_m)
                          else
                             qdr(1:4) = theomax(1:4)
                          endif
                          if(qdr(1).gt.theomax(1)) then
                             thscale  = theomax(1)/qdr(1)
                             qdr(1:4) = qdr(1:4) * thscale
                          endif
                          qdr(2) = sign(min(abs(qdr(2)),abs(theomax(2))),theomax(2))
                          qdr(3) = sign(min(abs(qdr(3)),abs(theomax(3))),theomax(3))
                          qdr(4) = sign(min(abs(qdr(4)),abs(theomax(4))),theomax(4))
                          intensity(inu,1:4) = xp * intensity(inu,1:4) + qdr(1:4)
                       enddo
                    endif
                 endif
              endif
2099          continue
           elseif((camera_tracemode.eq.1).or.(camera_tracemode.le.-2)) then
              !
              ! Do formal radiative transfer
              !
              inu = inu0
              !
              ! Backup snu and anu at previous crossing
              !
              anu_prev = anu_curr
              if(camera_stokesvector) then
                 snu_prev(1:4) = snu_curr(1:4)
                 jnu_prev(1:4) = jnu_curr(1:4)
              else
                 snu_prev(1) = snu_curr(1)
                 jnu_prev(1) = jnu_curr(1)
              endif
              !
              ! Also backup stuff specifically for lines, if the
              ! doppler catching method is switched on
              !
              if(camera_catch_doppler_line) then
                 ln_anu_prev = ln_anu_curr
                 ln_jnu_prev = ln_jnu_curr
                 sources_local_doppler_prev = sources_local_doppler_curr
                 sources_local_turb_prev = sources_local_turb_curr
                 sources_local_temp_prev = sources_local_temp_curr
                 sources_local_line_nup_prev(:) = sources_local_line_nup_curr(:)
                 sources_local_line_ndown_prev(:) = sources_local_line_ndown_curr(:)
              endif
              !
              ! Find snu and anu at new crossing (selective spherical trig inside sources_find_srcalp_interpol)
              !
              if(igrid_type.lt.100) then 
                 if(igrid_coord.lt.200) then
                    call sources_find_srcalp_interpol(      &
                         ray_cart_x,ray_cart_y,ray_cart_z,  &
                         snu_curr,anu_curr,camera_stokesvector, &
                         is_spher=(igrid_coord.ge.100))
                 else
                    stop 498
                 endif
              else
                 stop 499
              endif
              !
              ! If sources_interpol_jnu is set, then what we get back
              ! from the sources_find_srcalp_interpol() is in fact the
              ! emissivity j_nu instead of the source function S_nu.
              ! So translate either snu to jnu or vice versa.
              !
              if(sources_interpol_jnu) then
                 jnu_curr = snu_curr
                 snu_curr = jnu_curr / (anu_curr+1d-99)
              else
                 jnu_curr = snu_curr * (anu_curr+1d-99)
              endif
              !
              if(ray_index.gt.0) then
                 !
                 ! Decide if we do "normal" second order integration, or
                 ! if we take special care of Doppler shifts, i.e. catching
                 ! doppler jumps.
                 !
                 if(camera_catch_doppler_line) then
                    !
                    ! Special kind of integration: With doppler-catching.
                    ! This means that we are going to check at each integration
                    ! segment along the ray if the Doppler shift between the
                    ! start and finish of this ray segment is larger than 
                    ! some fraction of the local thermal+microturbulent line
                    ! width. If so, we will do substeps along this ray segment.
                    !
                    nu = camera_frequencies(inu)
                    !
                    ! Call the line module to make the final computation
                    ! from source function and nup and ndown to j_nu and 
                    ! alpha_nu for the endpoint of the current ray segment.
                    ! This is for the line contributions only. The continuum
                    ! stuff is already done before.
                    !
                    call lines_jnu_anu_from_nup_ndown(sources_vertex_lines_nractivetot, &
                         sources_local_line_nup_curr(:),&
                         sources_local_line_ndown_curr(:),&
                         sources_local_doppler_curr,&
                         sources_local_turb_curr,&
                         sources_local_temp_curr,&
                         camera_frequencies(inu),ln_anu_curr,ln_jnu_curr)
                    !
                    ! Now check if there is any line that Doppler-jumps
                    ! over the current wavelength-of-sight...
                    !
                    ! Do a loop over all active lines and do that check.
                    !
                    ! **** NOTE: This can be done more efficiently! ****
                    !
                    nsteps = 0
                    do ispec=1,lines_nr_species
                       !
                       ! Determine the local line width for this molecule,
                       ! times some safety margin. To be on the safe side
                       ! we take the smallest possible value.
                       !
                       temp  = min(sources_local_temp_curr, &
                                   sources_local_temp_prev )
                       duc   = ( min(sources_local_turb_curr, &
                                 sources_local_turb_prev ) + &
                                 sqrt(2*kk*temp/lines_umass(ispec)) ) / cc
                       margin = duc * lines_widthmargin
                       resol  = duc * camera_catch_doppler_resolution
                       !
                       ! Now loop over all active lines of this molecule
                       !
                       do ilactive=1,active_nrlines(ispec)
                          !
                          ! Which lines is this?
                          !
                          iline = active_lines(ilactive,ispec)
                          !
                          ! What is the rest-frame frequency?
                          !
                          nu0   = lines_nu0(iline,ispec)
                          !
                          ! What is the doppler-shifted frequency, i.e. the
                          ! frequency of line center in the lab frame (prev
                          ! and curr)? Note: If we use double-precision, we
                          ! are fine here.
                          !
                          nu0_prev = nu0 * ( 1.d0 + sources_local_doppler_prev )
                          nu0_curr = nu0 * ( 1.d0 + sources_local_doppler_curr )
                          !
                          ! Does a jump happen (distinguish two scenarios)?
                          !
                          if(nu0_curr.gt.nu0_prev) then
                             if((nu0_curr-nu0_prev.gt.resol*nu).and.  &
                                (nu0_curr.gt.nu*(1.d0-margin)).and.   &
                                (nu0_prev.lt.nu*(1.d0+margin))) then
                                !
                                ! Yes, we have a potentially dangerous jump!
                                ! Compute the required refinement, where 
                                ! for simplicity we simply refine the entire
                                ! ray segment (i.e. a slightly simpler
                                ! procedure than in Pontoppidan et al.)
                                !
                                nstp = (nu0_curr-nu0_prev)/(resol*nu+1.d-99)+1.d0
                                if(nstp.gt.10000) then
                                   write(stdo,*) 'ERROR during Doppler-catching of lines:'
                                   write(stdo,*) '      Local line width is so small that '
                                   write(stdo,*) '      I require more than 10000 refinement'
                                   write(stdo,*) '      steps in a single cell! This is'
                                   write(stdo,*) '      suspicious, so I stop.'
                                   write(stdo,*) '      nu       = ',nu
                                   write(stdo,*) '      nu0_line = ',nu0
                                   write(stdo,*) '      du/c     = ',duc
                                   write(stdo,*) '      nstp     = ',nstp
                                   stop
                                endif
                                if(nstp.gt.nsteps) nsteps=nstp
                             endif
                          else
                             if((nu0_prev-nu0_curr.gt.resol*nu).and.  &
                                (nu0_prev.gt.nu*(1.d0-margin)).and.   &
                                (nu0_curr.lt.nu*(1.d0+margin))) then
                                !
                                ! Yes, we have a potentially dangerous jump!
                                ! Compute the required refinement, where 
                                ! for simplicity we simply refine the entire
                                ! ray segment (i.e. a slightly simpler
                                ! procedure than in Pontoppidan et al.)
                                !
                                nstp = (nu0_prev-nu0_curr)/(resol*nu+1.d-99)+1.d0
                                if(nstp.gt.10000) then
                                   write(stdo,*) 'ERROR during Doppler-catching of lines:'
                                   write(stdo,*) '      Local line width is so small that '
                                   write(stdo,*) '      I require more than 10000 refinement'
                                   write(stdo,*) '      steps in a single cell! This is'
                                   write(stdo,*) '      suspicious, so I stop.'
                                   write(stdo,*) '      nu       = ',nu
                                   write(stdo,*) '      nu0_line = ',nu0
                                   write(stdo,*) '      du/c     = ',duc
                                   write(stdo,*) '      nstp     = ',nstp
                                   stop
                                endif
                                if(nstp.gt.nsteps) nsteps=nstp
                             endif
                          endif
                       enddo
                    enddo
                    !
                    ! Check if we have to do a substepping or
                    ! if we can integrate this ray segment in 
                    ! one step.
                    !
                    if(nsteps.eq.0) then
                       !
                       ! No substeps required (no doppler jump occurring).
                       ! Normal second order integration step of dust+lines
                       ! over the entire ray segment.
                       !
                       ! Create the total alpha_nu and j_nu
                       !
                       ap    = anu_prev + ln_anu_prev
                       ac    = anu_curr + ln_anu_curr
                       jp(1) = jnu_prev(1) + ln_jnu_prev
                       jc(1) = jnu_curr(1) + ln_jnu_curr
                       if(camera_stokesvector) then
                          jp(2:4) = jnu_prev(2:4)
                          jc(2:4) = jnu_curr(2:4)
                          sp(1:4) = jp(1:4)/(ap+1.d-99)
                          sc(1:4) = jc(1:4)/(ac+1.d-99)
                       else
                          sp(1) = jp(1)/(ap+1.d-99)
                          sc(1) = jc(1)/(ac+1.d-99)
                       endif
                       !
                       if(camera_tracemode.le.-2) then
                          !
                          ! Integration of the opacity and/or finding of the
                          ! tau=1 surface
                          !
                          dtau1     = 0.5d0 * ( ap + ac ) * ray_ds
                          if(camera_tracemode.eq.-2) then
                             !
                             ! Integration of the optacity to obtain the total optical depth
                             ! along the ray
                             !
                             intensity(inu,1) = intensity(inu,1) + dtau1
                          else
                             !
                             ! Find the tau=camera_taustop point in order to create 
                             ! a "tau=1" surface (or better: "tau=camera_tausurface").
                             !
                             dummy2 = intensity(inu,1) + dtau1
                             if(dummy2.ge.camera_taustop(inu)) then
                                !
                                ! We arrived at the taustop point
                                !
                                ! Self-consistency check
                                !
                                if(camera_nrrefine.gt.0) stop 9245
                                !
                                ! If we arrived here because camera_taustop(inu).le.0
                                ! then do a special treatment, otherwise continue as
                                ! normal
                                !
                                if(camera_taustop(inu).le.0.d0) then
                                   camera_xstop(inu) = -1d91
                                   camera_ystop(inu) = -1d91
                                   camera_zstop(inu) = -1d91
                                   camera_dstop(inu) = -1d91
                                else
                                   !
                                   ! Do a linear interpolation between tau and tau+dtau1
                                   !
                                   epstau = (camera_taustop(inu)-intensity(inu,1))/dtau1
                                   if((epstau.gt.1.d0).or.(epstau.lt.0.d0)) then
                                      write(stdo,*) epstau,dtau1,camera_taustop(inu)
                                      stop 9223
                                   endif
                                   !
                                   ! Find the 3-D position of the point where the linear
                                   ! interpolation put the tau=1 point
                                   !
                                   camera_xstop(inu) = ray_prev_x + epstau * (ray_cart_x - ray_prev_x)
                                   camera_ystop(inu) = ray_prev_y + epstau * (ray_cart_y - ray_prev_y)
                                   camera_zstop(inu) = ray_prev_z + epstau * (ray_cart_z - ray_prev_z)
                                   !
                                   ! Now perform the usual rotation into the image plane, so that
                                   ! the "image" is now this distace to the tau=1 plane.
                                   !
                                   if(.not.camera_localobserver) then
                                      !
                                      ! Observer at infinity: the "distance" is measured toward the 
                                      ! plane going through (0,0,0) perpendicular to the line of sight, 
                                      ! with positive value being toward the observer (more positive = 
                                      ! closer to the observer).
                                      !
                                      ! A rotation in the x,y plane, rotating horizontally around
                                      ! the pointing position.
                                      !
                                      xbk = camera_xstop(inu) - camera_pointing_position(1)
                                      ybk = camera_ystop(inu) - camera_pointing_position(2)
                                      !spx = camera_observer_cos_phi * xbk - camera_observer_sin_phi * ybk
                                      spy = camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
                                      !
                                      ! Then a rotation in the y,z plane
                                      !
                                      ybk = spy
                                      zbk = camera_zstop(inu) - camera_pointing_position(3)
                                      !spy = camera_observer_cos_theta * ybk + camera_observer_sin_theta * zbk
                                      spz =-camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
                                      !
                                      ! Take the z-value and put this into camera_dstop(inu)
                                      !
                                      camera_dstop(inu) = spz
                                   else 
                                      !
                                      ! Local observer: the "distance" is the true distance to the 
                                      ! observer (more positive = farther away from the observer).
                                      ! It can be useful for analysis purposes to find the tau=1 surface 
                                      ! to some specific point in the model
                                      !
                                      camera_dstop(inu) =                                            &
                                           sqrt((camera_observer_position(1)-camera_xstop(inu))**2 + &
                                           (camera_observer_position(2)-camera_ystop(inu))**2 +      &
                                           (camera_observer_position(3)-camera_zstop(inu))**2)
                                   endif
                                endif
                                !
                                ! Reset the taustop to infinity
                                !
                                camera_taustop(inu) = 1d91
                                !
                             endif
                             !
                             ! Continue integrating the optical depth
                             !
                             intensity(inu,1) = dummy2
                          endif
                       else
                          !
                          ! Integration of the radiative transfer equation.
                          ! Second order integration (i.e. integrating
                          ! a first order approximation of the opacity and source
                          ! functions).
                          !
                          dtau1     = 0.5d0 * ( ap + ac ) * ray_ds
                          if(camera_stokesvector) then
                             theomax(1:4)   = 0.5d0 * ( jp(1:4) + jc(1:4) ) * ray_ds
                          else
                             theomax(1)   = 0.5d0 * ( jp(1) + jc(1) ) * ray_ds
                          endif
                          if(dtau1.gt.1.d-6) then
                             xp = exp(-dtau1)
                             e0 = 1.d0 - xp
                             e1 = dtau1 - e0
                             bx = e1 / dtau1
                             ax = e0 - bx
                          else
                             ax = 0.5d0 * dtau1
                             bx = 0.5d0 * dtau1
                             xp = 1.d0 - dtau1 
                          endif
                          if(camera_stokesvector) then
                             if(dtau1.gt.1e-9) then
                                qdr(1:4) = ax * sp(1:4) + bx * sc(1:4)
                             else
                                qdr(1:4) = theomax(1:4)
                             endif
                             if(qdr(1).gt.theomax(1)) then
                                thscale = theomax(1)/qdr(1)
                                qdr(1:4) = qdr(1:4) * thscale
                             endif
                             qdr(2) = min(qdr(2),theomax(2))
                             qdr(3) = min(qdr(3),theomax(3))
                             qdr(4) = min(qdr(4),theomax(4))
                             intensity(inu,1:4) = xp * intensity(inu,1:4) + qdr(1:4)
                          else
                             if(dtau1.gt.1e-9) then
                                qdr(1) = ax * sp(1) + bx * sc(1)
                             else
                                qdr(1) = theomax(1)
                             endif
                             qdr(1) = min(qdr(1),theomax(1))
                             intensity(inu,1) = xp * intensity(inu,1) + qdr(1)
                          endif
                       endif
                    else
                       !
                       ! Yes, we have a doppler jump here: A line shifts
                       ! across our current wavelength by more than
                       ! camera_catch_doppler_resolution times the local
                       ! (thermal+turbulent) line width.
                       !
                       ! So we have to do sub-stepping to resolve this
                       ! line doppler shift.
                       !
                       ap    = anu_prev    + ln_anu_prev
                       jp(1) = jnu_prev(1) + ln_jnu_prev
                       if(camera_stokesvector) then
                          jp(2:4) = jnu_prev(2:4)
                          sp(1:4) = jp(1:4)/(ap+1.d-99)
                       else
                          sp(1)   = jp(1)/(ap+1.d-99)
                       endif
                       !
                       ! Memorize the "current" quantities at the end of
                       ! the present ray segment
                       !
                       sources_local_line_nup_end(:)     = sources_local_line_nup_curr(:)
                       sources_local_line_ndown_end(:)   = sources_local_line_ndown_curr(:)
                       sources_local_doppler_end         = sources_local_doppler_curr
                       sources_local_turb_end            = sources_local_turb_curr
                       sources_local_temp_end            = sources_local_temp_curr
                       if(lines_profile.eq.1) lorentz_end = lines_ray_lorentz_delta(1)
                       !
                       ! Do loop over substepping
                       !
                       do istep=1,nsteps
                          !
                          ! Fraction of the ray segment that we are now
                          !
                          eps  = (istep*1.d0)/nsteps
                          eps1 = 1.d0-eps
                          !
                          ! Find new "current" quantities, by linear interpolation
                          ! between begin and end of this segment ("prev" and "end")
                          !
                          sources_local_line_nup_curr(:)     = eps1 * sources_local_line_nup_prev(:)  + &
                                                               eps * sources_local_line_nup_end(:)
                          sources_local_line_ndown_curr(:)   = eps1 * sources_local_line_ndown_prev(:) + &
                                                               eps * sources_local_line_ndown_end(:)
                          sources_local_doppler_curr         = eps1 * sources_local_doppler_prev         + &
                                                               eps * sources_local_doppler_end
                          sources_local_turb_curr            = eps1 * sources_local_turb_prev            + &
                                                               eps * sources_local_turb_end
                          sources_local_temp_curr            = eps1 * sources_local_temp_prev            + &
                                                               eps * sources_local_temp_end
                          if(lines_profile.eq.1) lines_ray_lorentz_delta(1) = eps1*lorentz_prev + eps*lorentz_end
                          !
                          ! Now calculate the alpha_nu and j_nu again
                          !
                          call lines_jnu_anu_from_nup_ndown(sources_vertex_lines_nractivetot, &
                               sources_local_line_nup_curr(:),&
                               sources_local_line_ndown_curr(:),&
                               sources_local_doppler_curr,&
                               sources_local_turb_curr,&
                               sources_local_temp_curr,&
                               camera_frequencies(inu),ln_anu_curr,ln_jnu_curr)
                          ac    = eps1*anu_prev    + eps*anu_curr    + ln_anu_curr
                          jc(1) = eps1*jnu_prev(1) + eps*jnu_curr(1) + ln_jnu_curr    ! BUGFIX 02.09.2012
                          if(camera_stokesvector) then
                             jc(2:4) = eps1*jnu_prev(2:4) + eps*jnu_curr(2:4)
                             sc(1:4) = jc(1:4)/(ac+1.d-99)
                          else
                             sc(1) = jc(1)/(ac+1.d-99)
                          endif
                          !
                          ! Now the integration step
                          !
                          if(camera_tracemode.le.-2) then
                             !
                             ! Integration of the optacity and/or finding of the
                             ! tau=1 surface
                             !
                             dtau1 = 0.5d0 * ( ap + ac ) * ray_ds / nsteps
                             if(camera_tracemode.eq.-2) then
                                !
                                ! Integration of the optacity to obtain the optical depth
                                ! (useful for debugging etc)
                                !
                                intensity(inu,1) = intensity(inu,1) + dtau1
                             else
                                !
                                ! Find the tau=camera_taustop point in order to create 
                                ! a "tau=1" surface (or better: "tau=camera_tausurface").
                                !
                                dummy2 = intensity(inu,1) + dtau1
                                if(dummy2.ge.camera_taustop(inu)) then
                                   !
                                   ! We arrived at the taustop point
                                   !
                                   ! Self-consistency check
                                   !
                                   if(camera_nrrefine.gt.0) stop 9245
                                   !
                                   ! If we arrived here because camera_taustop(inu).le.0
                                   ! then do a special treatment, otherwise continue as
                                   ! normal
                                   !
                                   if(camera_taustop(inu).le.0.d0) then
                                      camera_xstop(inu) = -1d91
                                      camera_ystop(inu) = -1d91
                                      camera_zstop(inu) = -1d91
                                      camera_dstop(inu) = -1d91
                                   else
                                      !
                                      ! Do a linear interpolation between tau and tau+dtau1
                                      !
                                      epstau = (camera_taustop(inu)-intensity(inu,1))/dtau1
                                      if((epstau.gt.1.d0).or.(epstau.lt.0.d0)) then
                                         write(stdo,*) epstau,dtau1,camera_taustop(inu)
                                         stop 9223
                                      endif
                                      !
                                      ! Find the 3-D position of the point where the linear
                                      ! interpolation put the tau=1 point. Note that we must
                                      ! here take into account the substepping (doppler catching)
                                      !
                                      eps0 = (istep*1.d0-1.d0)/nsteps
                                      rx0  = ray_prev_x + eps0 * (ray_cart_x - ray_prev_x)
                                      ry0  = ray_prev_y + eps0 * (ray_cart_y - ray_prev_y)
                                      rz0  = ray_prev_z + eps0 * (ray_cart_z - ray_prev_z)
                                      rx1  = ray_prev_x + eps * (ray_cart_x - ray_prev_x)
                                      ry1  = ray_prev_y + eps * (ray_cart_y - ray_prev_y)
                                      rz1  = ray_prev_z + eps * (ray_cart_z - ray_prev_z)
                                      camera_xstop(inu) = rx0 + epstau * (rx1 - rx0)
                                      camera_ystop(inu) = ry0 + epstau * (ry1 - ry0)
                                      camera_zstop(inu) = rz0 + epstau * (rz1 - rz0)
                                      !
                                      ! Now perform the usual rotation into the image plane, so that
                                      ! the "image" is now this distace to the tau=1 plane.
                                      !
                                      if(.not.camera_localobserver) then
                                         !
                                         ! Observer at infinity: the "distance" is measured toward the 
                                         ! plane going through (0,0,0) perpendicular to the line of sight, 
                                         ! with positive value being toward the observer (more positive = 
                                         ! closer to the observer).
                                         !
                                         ! A rotation in the x,y plane, rotating horizontally around
                                         ! the pointing position.
                                         !
                                         xbk = camera_xstop(inu) - camera_pointing_position(1)
                                         ybk = camera_ystop(inu) - camera_pointing_position(2)
                                         !spx = camera_observer_cos_phi * xbk - camera_observer_sin_phi * ybk
                                         spy = camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
                                         !
                                         ! Then a rotation in the y,z plane
                                         !
                                         ybk = spy
                                         zbk = camera_zstop(inu) - camera_pointing_position(3)
                                         !spy = camera_observer_cos_theta * ybk + camera_observer_sin_theta * zbk
                                         spz =-camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
                                         !
                                         ! Take the z-value and put this into "intensity(inu,1)"
                                         !
                                         camera_dstop(inu) = spz
                                      else 
                                         !
                                         ! Local observer: the "distance" is the true distance to the 
                                         ! observer (more positive = farther away from the observer).
                                         ! It can be useful for analysis purposes to find the tau=1 surface 
                                         ! to some specific point in the model
                                         !
                                         camera_dstop(inu) =                                            &
                                              sqrt((camera_observer_position(1)-camera_xstop(inu))**2 + &
                                              (camera_observer_position(2)-camera_ystop(inu))**2 +      &
                                              (camera_observer_position(3)-camera_zstop(inu))**2)
                                      endif
                                      !
                                      ! Reset the taustop to infinity
                                      !
                                      camera_taustop(inu) = 1d91
                                      !
                                   endif
                                endif
                                !
                                ! Continue integrating the optical depth
                                !
                                intensity(inu,1) = dummy2
                             endif
                          else
                             !
                             ! Integration of the radiative transfer equation.
                             ! Second order integration (i.e. integrating
                             ! a first order approximation of the opacity and source
                             ! functions).
                             !
                             dtau1     = 0.5d0 * ( ap + ac ) * ray_ds / nsteps
                             if(camera_stokesvector) then
                                theomax(1:4) = 0.5d0 * ( jp(1:4) + jc(1:4) ) * ray_ds / nsteps
                             else
                                theomax(1)   = 0.5d0 * ( jp(1) + jc(1) ) * ray_ds / nsteps
                             endif
                             if(dtau1.gt.1.d-6) then
                                xp = exp(-dtau1)
                                e0 = 1.d0 - xp
                                e1 = dtau1 - e0
                                bx = e1 / dtau1
                                ax = e0 - bx
                             else
                                ax = 0.5d0 * dtau1
                                bx = 0.5d0 * dtau1
                                xp = 1.d0 - dtau1 
                             endif
                             if(camera_stokesvector) then
                                if(dtau1.gt.1e-9) then
                                   qdr(1:4) = ax * sp(1:4) + bx * sc(1:4)
                                else
                                   qdr(1:4) = theomax(1:4)
                                endif
                                if(qdr(1).gt.theomax(1)) then
                                   thscale = theomax(1)/qdr(1)
                                   qdr(1:4) = qdr(1:4) * thscale
                                endif
                                qdr(2) = min(qdr(2),theomax(2))
                                qdr(3) = min(qdr(3),theomax(3))
                                qdr(4) = min(qdr(4),theomax(4))
                                intensity(inu,1:4) = xp * intensity(inu,1:4) + qdr(1:4)
                             else
                                if(dtau1.gt.1e-9) then
                                   qdr(1) = ax * sp(1) + bx * sc(1)
                                else
                                   qdr(1) = theomax(1)
                                endif
                                qdr(1) = min(qdr(1),theomax(1))
                                intensity(inu,1) = xp * intensity(inu,1) + qdr(1)
                             endif
                          endif
                          !
                          ! Now shift curr to prev
                          !
                          ap = ac
                          if(camera_stokesvector) then
                             jp(1:4) = jc(1:4)
                             sp(1:4) = sc(1:4)
                          else
                             jp(1) = jc(1)
                             sp(1) = sc(1)
                          endif
                          !
                          ! Now next substep
                          !
                       enddo
                    endif
                 else
                    !
                    ! Normal kind of integration (no sub-stepping and thus
                    ! no doppler catching). Here the anu and jnu already 
                    ! contain the line contributions.
                    !
                    if(camera_tracemode.le.-2) then
                       !
                       ! Integration of the optacity and/or finding of the
                       ! tau=1 surface
                       !
                       dtau1 = 0.5d0 * ( anu_prev + anu_curr ) * ray_ds
                       if(camera_tracemode.eq.-2) then
                          !
                          ! Integration of the optacity to obtain the optical depth
                          ! (useful for debugging etc)
                          !
                          intensity(inu,1) = intensity(inu,1) + dtau1
                       else
                          !
                          ! Find the tau=camera_taustop point in order to create 
                          ! a "tau=1" surface (or better: "tau=camera_tausurface").
                          !
                          dummy2 = intensity(inu,1) + dtau1
                          if(dummy2.ge.camera_taustop(inu)) then
                             !
                             ! We arrived at the taustop point
                             !
                             ! Self-consistency check
                             !
                             if(camera_nrrefine.gt.0) stop 9245
                             !
                             ! If we arrived here because camera_taustop(inu).le.0
                             ! then do a special treatment, otherwise continue as
                             ! normal
                             !
                             if(camera_taustop(inu).le.0.d0) then
                                camera_xstop(inu) = -1d91
                                camera_ystop(inu) = -1d91
                                camera_zstop(inu) = -1d91
                                camera_dstop(inu) = -1d91
                             else
                                !
                                ! Do a linear interpolation between tau and tau+dtau1
                                !
                                epstau = (camera_taustop(inu)-intensity(inu,1))/dtau1
                                if((epstau.gt.1.d0).or.(epstau.lt.0.d0)) then
                                   write(stdo,*) epstau,dtau1,camera_taustop(inu)
                                   stop 9223
                                endif
                                !
                                ! Find the 3-D position of the point where the linear
                                ! interpolation put the tau=1 point
                                !
                                camera_xstop(inu) = ray_prev_x + epstau * (ray_cart_x - ray_prev_x)
                                camera_ystop(inu) = ray_prev_y + epstau * (ray_cart_y - ray_prev_y)
                                camera_zstop(inu) = ray_prev_z + epstau * (ray_cart_z - ray_prev_z)
                                !
                                ! Now perform the usual rotation into the image plane, so that
                                ! the "image" is now this distace to the tau=1 plane.
                                !
                                if(.not.camera_localobserver) then
                                   !
                                   ! Observer at infinity: the "distance" is measured toward the 
                                   ! plane going through (0,0,0) perpendicular to the line of sight, 
                                   ! with positive value being toward the observer (more positive = 
                                   ! closer to the observer).
                                   !
                                   ! A rotation in the x,y plane, rotating horizontally around
                                   ! the pointing position.
                                   !
                                   xbk = camera_xstop(inu) - camera_pointing_position(1)
                                   ybk = camera_ystop(inu) - camera_pointing_position(2)
                                   !spx = camera_observer_cos_phi * xbk - camera_observer_sin_phi * ybk
                                   spy = camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
                                   !
                                   ! Then a rotation in the y,z plane
                                   !
                                   ybk = spy
                                   zbk = camera_zstop(inu) - camera_pointing_position(3)
                                   !spy = camera_observer_cos_theta * ybk + camera_observer_sin_theta * zbk
                                   spz =-camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
                                   !
                                   ! Take the z-value and put this into "intensity(inu,1)"
                                   !
                                   camera_dstop(inu) = spz
                                else 
                                   !
                                   ! Local observer: the "distance" is the true distance to the 
                                   ! observer (more positive = farther away from the observer).
                                   ! It can be useful for analysis purposes to find the tau=1 surface 
                                   ! to some specific point in the model
                                   !
                                   camera_dstop(inu) =                                            &
                                        sqrt((camera_observer_position(1)-camera_xstop(inu))**2 + &
                                        (camera_observer_position(2)-camera_ystop(inu))**2 +      &
                                        (camera_observer_position(3)-camera_zstop(inu))**2)
                                endif
                                !
                                ! Reset the taustop to infinity
                                !
                                camera_taustop(inu) = 1d91
                                !
                             endif
                          endif
                          !
                          ! Continue integrating the optical depth
                          !
                          intensity(inu,1) = dummy2
                       endif
                    else
                       !
                       ! Integration of the radiative transfer equation.
                       ! Second order integration (i.e. integrating
                       ! a first order approximation of the opacity and source
                       ! functions).
                       !
                       dtau1     = 0.5d0 * ( anu_prev + anu_curr ) * ray_ds
                       if(camera_stokesvector) then
                          theomax(1:4) = 0.5d0 * ( jnu_prev(1:4) + jnu_curr(1:4) ) * ray_ds
                       else
                          theomax(1)   = 0.5d0 * ( jnu_prev(1) + jnu_curr(1) ) * ray_ds
                       endif
                       if(dtau1.le.1.d-6) then
                          ax = 0.5d0 * dtau1
                          bx = 0.5d0 * dtau1
                          xp = 1.d0 - dtau1
                       elseif(dtau1.le.1.d-3) then
                          bx = dtau1 * (0.5d0 - dtau1*(0.16666666666666666d0 - dtau1*(0.041666666666666664d0 - &
                               dtau1*(0.0083333333333333332d0 - dtau1*0.0013888888888888889d0))))
                          ax = dtau1 * (0.5d0 - dtau1*(0.33333333333333331d0 - dtau1*(0.125d0 - &
                               dtau1*(0.033333333333333333d0 - dtau1*0.0069444444444444441d0))))
                          xp = 1.d0 - (ax + bx)
                       elseif(dtau1.gt.710.d0) then
                          xp = 0.d0
                          bx = (dtau1 - 1.d0) / dtau1
                          ax = 1.d0 - bx
                       else
                          xp = exp(-dtau1)
                          e0 = 1.d0 - xp
                          e1 = dtau1 - e0
                          bx = e1 / dtau1
                          ax = e0 - bx
                       endif
                       if(camera_stokesvector) then
                          if(dtau1.gt.1e-9) then
                             qdr(1:4) = ax * snu_prev(1:4) + bx * snu_curr(1:4)
                          else
                             qdr(1:4) = theomax(1:4)
                          endif
                          if(qdr(1).gt.theomax(1)) then
                             thscale = theomax(1)/qdr(1)
                             qdr(1:4) = qdr(1:4) * thscale
                          endif
                          qdr(2) = sign(min(abs(qdr(2)),abs(theomax(2))),theomax(2))
                          qdr(3) = sign(min(abs(qdr(3)),abs(theomax(3))),theomax(3))
                          qdr(4) = sign(min(abs(qdr(4)),abs(theomax(4))),theomax(4))
                          intensity(inu,1:4) = xp * intensity(inu,1:4) + qdr(1:4)
                       else
                          if(dtau1.gt.1e-9) then
                             qdr(1) = ax * snu_prev(1) + bx * snu_curr(1)
                          else
                             qdr(1) = theomax(1)
                          endif
                          qdr(1) = min(qdr(1),theomax(1))
                          intensity(inu,1) = xp * intensity(inu,1) + qdr(1)
                       endif
                    endif
                 endif
              endif
              !
           elseif(camera_tracemode.eq.-1) then
              !
              ! Simply integrate the dust density
              !
              ! Make 'intensity' the integrated density (column density)
              !
              if(ray_index.gt.0) then
                 do ispec=1,dust_nr_species
                    intensity(1,1) = intensity(1,1) + dustdens(ispec,ray_index) * ray_ds
                 enddo
              endif
              !
           else
              write(stdo,*) 'ERROR in camera module:'
              write(stdo,*) 'Do not know tracemode = ',camera_tracemode
              stop
           endif
           !
        else
           !
           ! First order integration. Cell-based scheme.
           !
           if(alignment_mode.eq.0) then
              if(ray_index.gt.0) then
              !
              ! Fast path using precomputed cell cache for continuum RT / optical depth
              !
              if(use_cache) then
                 if(camera_tracemode.eq.1) then
                    xp_max = sources_cache_alpmax(ray_index) * ray_ds
                    if(xp_max.gt.0.d0) then
                       if(camera_stokesvector) then
                          if(nf_c.eq.1) then
                             xp = xp_max
                             if(xp.gt.1d-4) then
                                if(xp.gt.700.d0) then
                                   ex_v  = 0.d0
                                   ex1_v = 1.d0
                                else
                                   ex_v  = exp(-xp)
                                   ex1_v = 1.d0 - ex_v
                                endif
                             else
                                ex1_v = xp
                                ex_v  = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                             endif
                             intensity(inu0,1) = ex_v * intensity(inu0,1) + ex1_v * sources_cache_src(1,1,ray_index)
                             intensity(inu0,2) = ex_v * intensity(inu0,2) + ex1_v * sources_cache_src(1,2,ray_index)
                             intensity(inu0,3) = ex_v * intensity(inu0,3) + ex1_v * sources_cache_src(1,3,ray_index)
                             intensity(inu0,4) = ex_v * intensity(inu0,4) + ex1_v * sources_cache_src(1,4,ray_index)
                          elseif(xp_max.le.1d-4) then
                             !$OMP SIMD PRIVATE(k_cache,inu,xp,ex_v)
                             do k_cache=1,nf_c
                                inu  = inu0 + k_cache - 1
                                xp   = sources_cache_alp(k_cache,ray_index) * ray_ds
                                ex_v = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                                intensity(inu,1) = ex_v * intensity(inu,1) + xp * sources_cache_src(k_cache,1,ray_index)
                                intensity(inu,2) = ex_v * intensity(inu,2) + xp * sources_cache_src(k_cache,2,ray_index)
                                intensity(inu,3) = ex_v * intensity(inu,3) + xp * sources_cache_src(k_cache,3,ray_index)
                                intensity(inu,4) = ex_v * intensity(inu,4) + xp * sources_cache_src(k_cache,4,ray_index)
                             enddo
                          else
                             !$OMP SIMD PRIVATE(k_cache,inu,xp,ex_v,ex1_v,ex_s)
                             do k_cache=1,nf_c
                                inu   = inu0 + k_cache - 1
                                xp    = sources_cache_alp(k_cache,ray_index) * ray_ds
                                ex_v  = exp(-min(xp, 709.d0))
                                ex_v  = merge(0.d0, ex_v, xp.gt.700.d0)
                                ex1_v = 1.d0 - ex_v
                                ex_s  = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                                ex_v  = merge(ex_s, ex_v, xp.le.1d-4)
                                ex1_v = merge(xp, ex1_v, xp.le.1d-4)
                                intensity(inu,1) = ex_v * intensity(inu,1) + ex1_v * sources_cache_src(k_cache,1,ray_index)
                                intensity(inu,2) = ex_v * intensity(inu,2) + ex1_v * sources_cache_src(k_cache,2,ray_index)
                                intensity(inu,3) = ex_v * intensity(inu,3) + ex1_v * sources_cache_src(k_cache,3,ray_index)
                                intensity(inu,4) = ex_v * intensity(inu,4) + ex1_v * sources_cache_src(k_cache,4,ray_index)
                             enddo
                          endif
                       else
                          if(nf_c.eq.1) then
                             xp = xp_max
                             if(xp.gt.1d-4) then
                                if(xp.gt.700.d0) then
                                   ex_v  = 0.d0
                                   ex1_v = 1.d0
                                else
                                   ex_v  = exp(-xp)
                                   ex1_v = 1.d0 - ex_v
                                endif
                             else
                                ex1_v = xp
                                ex_v  = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                             endif
                             intensity(inu0,1) = ex_v * intensity(inu0,1) + ex1_v * sources_cache_src(1,1,ray_index)
                          else
                             call radmc_rt1st_cached_avx2(int(nf_c,c_int), ray_ds, xp_max, &
                                  sources_cache_alp(1,ray_index), sources_cache_src(1,1,ray_index), &
                                  intensity(inu0,1))
                          endif
                       endif
                    endif
                 elseif(camera_tracemode.eq.-2) then
                    do inu=inu0,inu1
                       intensity(inu,1) = intensity(inu,1) + sources_cache_alp(inu-inu0+1,ray_index) * ray_ds
                    enddo
                 elseif(camera_tracemode.le.-3) then
                    do inu=inu0,inu1
                       dtau1  = sources_cache_alp(inu-inu0+1,ray_index) * ray_ds
                       dummy2 = intensity(inu,1) + dtau1
                       if(dummy2.ge.camera_taustop(inu)) then
                          if(camera_nrrefine.gt.0) stop 9245
                          if(camera_taustop(inu).le.0.d0) then
                             camera_xstop(inu) = -1d91
                             camera_ystop(inu) = -1d91
                             camera_zstop(inu) = -1d91
                             camera_dstop(inu) = -1d91
                          else
                             epstau = (camera_taustop(inu)-intensity(inu,1))/dtau1
                             if((epstau.gt.1.d0).or.(epstau.lt.0.d0)) then
                                write(stdo,*) epstau,dtau1,camera_taustop(inu)
                                stop 9223
                             endif
                             camera_xstop(inu) = ray_prev_x + epstau * (ray_cart_x - ray_prev_x)
                             camera_ystop(inu) = ray_prev_y + epstau * (ray_cart_y - ray_prev_y)
                             camera_zstop(inu) = ray_prev_z + epstau * (ray_cart_z - ray_prev_z)
                             if(.not.camera_localobserver) then
                                xbk = camera_xstop(inu) - camera_pointing_position(1)
                                ybk = camera_ystop(inu) - camera_pointing_position(2)
                                spy = camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
                                ybk = spy
                                zbk = camera_zstop(inu) - camera_pointing_position(3)
                                spz =-camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
                                camera_dstop(inu) = spz
                             else
                                camera_dstop(inu) =                                            &
                                     sqrt((camera_observer_position(1)-camera_xstop(inu))**2 + &
                                     (camera_observer_position(2)-camera_ystop(inu))**2 +      &
                                     (camera_observer_position(3)-camera_zstop(inu))**2)
                             endif
                             camera_taustop(inu) = 1d91
                          endif
                       endif
                       intensity(inu,1) = dummy2
                    enddo
                 endif
              elseif(use_cache_2d) then
                 block
                    double precision :: alp_2d, xav_2d, yav_2d, phi_2d, invalp_2d
                    integer :: iphi_2d, inu_sc
                    alp_2d = sources_cache_alp(1, ray_index)
                    xp     = alp_2d * ray_ds
                    if(xp.gt.0.d0) then
                       if(xp.gt.1d-4) then
                          if(xp.gt.700.d0) then
                             ex_v = 0.d0; ex1_v = 1.d0
                          else
                             ex_v = exp(-xp); ex1_v = 1.d0 - ex_v
                          endif
                       else
                          ex1_v = xp
                          ex_v  = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                       endif
                       xav_2d = 0.5d0 * (ray_cart_x + ray_prev_x)
                       yav_2d = 0.5d0 * (ray_cart_y + ray_prev_y)
                       if((xav_2d.eq.0.d0).and.(yav_2d.eq.0.d0)) then
                          phi_2d = pi + pihalf
                       else
                          phi_2d = atan2(yav_2d, xav_2d)
                          if(phi_2d.lt.0.d0) phi_2d = phi_2d + twopi
                       endif
                       iphi_2d = floor(dust_2daniso_nphi * phi_2d / twopi) + 1
                       if(iphi_2d.lt.1) iphi_2d = 1
                       if(iphi_2d.gt.dust_2daniso_nphi) iphi_2d = dust_2daniso_nphi
                       if(camera_mcscat_monochromatic) then
                          inu_sc = 1
                       else
                          inu_sc = inu0
                       endif
                       invalp_2d = ex1_v / (alp_2d + 1.d-199)
                       intensity(inu0,1) = ex_v * intensity(inu0,1) + invalp_2d * &
                            (sources_cache_src(1,1,ray_index) + 0.5d0*(mcscat_scatsrc_iquv(inu_sc,ray_index,1,iphi_2d) + &
                             mcscat_scatsrc_iquv(inu_sc,ray_index,1,iphi_2d+1)))
                       if(camera_stokesvector) then
                          intensity(inu0,2) = ex_v * intensity(inu0,2) + invalp_2d * &
                               0.5d0*(mcscat_scatsrc_iquv(inu_sc,ray_index,2,iphi_2d) + mcscat_scatsrc_iquv(inu_sc,ray_index,2,iphi_2d+1))
                          intensity(inu0,3) = ex_v * intensity(inu0,3) + invalp_2d * &
                               0.5d0*(mcscat_scatsrc_iquv(inu_sc,ray_index,3,iphi_2d) + mcscat_scatsrc_iquv(inu_sc,ray_index,3,iphi_2d+1))
                          intensity(inu0,4) = ex_v * intensity(inu0,4) + invalp_2d * &
                               0.5d0*(mcscat_scatsrc_iquv(inu_sc,ray_index,4,iphi_2d) + mcscat_scatsrc_iquv(inu_sc,ray_index,4,iphi_2d+1))
                       endif
                    endif
                 end block
              else
              !
              ! Uncached path: compute src and alp locally
              !
              if(camera_tracemode.ne.-1) then
                 call sources_get_src_alp(inu0,inu1,nrfreq,src,alp,camera_stokesvector)
              endif
              !
              ! Now do the integration of the formal transfer equation
              !
              if(camera_tracemode.eq.1) then
                 if(nf_c.eq.1) then
                    xp = alp(inu0) * ray_ds
                    if(xp.gt.0.d0) then
                       if(xp.gt.1d-4) then
                          if(xp.gt.700.d0) then
                             ex_v  = 0.d0
                             ex1_v = 1.d0
                          else
                             ex_v  = exp(-xp)
                             ex1_v = 1.d0 - ex_v
                          endif
                       else
                          ex1_v = xp
                          ex_v  = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                       endif
                       intensity(inu0,1) = ex_v * intensity(inu0,1) + ex1_v * src(inu0,1)
                       if(camera_stokesvector) then
                          intensity(inu0,2) = ex_v * intensity(inu0,2) + ex1_v * src(inu0,2)
                          intensity(inu0,3) = ex_v * intensity(inu0,3) + ex1_v * src(inu0,3)
                          intensity(inu0,4) = ex_v * intensity(inu0,4) + ex1_v * src(inu0,4)
                       endif
                    elseif(xp.lt.0.d0) then
                       stop 7329
                    endif
                 else
                    min_alp = minval(alp(inu0:inu1))
                    if(min_alp.lt.0.d0) stop 7329
                    xp_max = maxval(alp(inu0:inu1)) * ray_ds
                    if(xp_max.gt.0.d0) then
                       if(camera_stokesvector) then
                          if(xp_max.le.1d-4) then
                             !$OMP SIMD PRIVATE(inu,xp,ex_v)
                             do inu=inu0,inu1
                                xp   = alp(inu) * ray_ds
                                ex_v = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                                intensity(inu,1) = ex_v * intensity(inu,1) + xp * src(inu,1)
                                intensity(inu,2) = ex_v * intensity(inu,2) + xp * src(inu,2)
                                intensity(inu,3) = ex_v * intensity(inu,3) + xp * src(inu,3)
                                intensity(inu,4) = ex_v * intensity(inu,4) + xp * src(inu,4)
                             enddo
                          else
                             !$OMP SIMD PRIVATE(inu,xp,ex_v,ex1_v,ex_s)
                             do inu=inu0,inu1
                                xp    = alp(inu) * ray_ds
                                ex_v  = exp(-min(xp, 709.d0))
                                ex_v  = merge(0.d0, ex_v, xp.gt.700.d0)
                                ex1_v = 1.d0 - ex_v
                                ex_s  = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                                ex_v  = merge(ex_s, ex_v, xp.le.1d-4)
                                ex1_v = merge(xp, ex1_v, xp.le.1d-4)
                                intensity(inu,1) = ex_v * intensity(inu,1) + ex1_v * src(inu,1)
                                intensity(inu,2) = ex_v * intensity(inu,2) + ex1_v * src(inu,2)
                                intensity(inu,3) = ex_v * intensity(inu,3) + ex1_v * src(inu,3)
                                intensity(inu,4) = ex_v * intensity(inu,4) + ex1_v * src(inu,4)
                             enddo
                          endif
                       else
                          if(xp_max.le.1d-4) then
                             !$OMP SIMD PRIVATE(inu,xp,ex_v)
                             do inu=inu0,inu1
                                xp   = alp(inu) * ray_ds
                                ex_v = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                                intensity(inu,1) = ex_v * intensity(inu,1) + xp * src(inu,1)
                             enddo
                          else
                             !$OMP SIMD PRIVATE(inu,xp,ex_v,ex1_v,ex_s)
                             do inu=inu0,inu1
                                xp    = alp(inu) * ray_ds
                                ex_v  = exp(-min(xp, 709.d0))
                                ex_v  = merge(0.d0, ex_v, xp.gt.700.d0)
                                ex1_v = 1.d0 - ex_v
                                ex_s  = 1.d0 - xp*(1.d0 - xp*(0.5d0 - xp*(0.16666666666666666d0 - xp*0.041666666666666664d0)))
                                ex_v  = merge(ex_s, ex_v, xp.le.1d-4)
                                ex1_v = merge(xp, ex1_v, xp.le.1d-4)
                                intensity(inu,1) = ex_v * intensity(inu,1) + ex1_v * src(inu,1)
                             enddo
                          endif
                       endif
                    endif
                 endif
                 !
              elseif(camera_tracemode.eq.-1) then
                 !
                 ! Simply integrate the dust density (thread-safe direct lookup)
                 !
                 do ispec=1,dust_nr_species
                    intensity(inu0,1) = intensity(inu0,1) + dustdens(ispec,ray_index) * ray_ds
                 enddo
                 !
              elseif(camera_tracemode.le.-2) then
                 !
                 ! Integration of the opacity and/or finding of the tau=1 surface
                 !
                 if(camera_tracemode.eq.-2) then
                    do inu=inu0,inu1
                       intensity(inu,1) = intensity(inu,1) + alp(inu) * ray_ds
                    enddo
                 else
                    do inu=inu0,inu1
                       dtau1 = alp(inu) * ray_ds
                       dummy2 = intensity(inu,1) + dtau1
                       if(dummy2.ge.camera_taustop(inu)) then
                          if(camera_nrrefine.gt.0) stop 9245
                          if(camera_taustop(inu).le.0.d0) then
                             camera_xstop(inu) = -1d91
                             camera_ystop(inu) = -1d91
                             camera_zstop(inu) = -1d91
                             camera_dstop(inu) = -1d91
                          else
                             epstau = (camera_taustop(inu)-intensity(inu,1))/dtau1
                             if((epstau.gt.1.d0).or.(epstau.lt.0.d0)) then
                                write(stdo,*) epstau,dtau1,camera_taustop(inu)
                                stop 9223
                             endif
                             camera_xstop(inu) = ray_prev_x + epstau * (ray_cart_x - ray_prev_x)
                             camera_ystop(inu) = ray_prev_y + epstau * (ray_cart_y - ray_prev_y)
                             camera_zstop(inu) = ray_prev_z + epstau * (ray_cart_z - ray_prev_z)
                             if(.not.camera_localobserver) then
                                xbk = camera_xstop(inu) - camera_pointing_position(1)
                                ybk = camera_ystop(inu) - camera_pointing_position(2)
                                spy = camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
                                ybk = spy
                                zbk = camera_zstop(inu) - camera_pointing_position(3)
                                spz =-camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
                                camera_dstop(inu) = spz
                             else 
                                camera_dstop(inu) =                                            &
                                     sqrt((camera_observer_position(1)-camera_xstop(inu))**2 + &
                                     (camera_observer_position(2)-camera_ystop(inu))**2 +      &
                                     (camera_observer_position(3)-camera_zstop(inu))**2)
                             endif
                             camera_taustop(inu) = 1d91
                          endif
                       endif
                       intensity(inu,1) = dummy2
                    enddo
                 endif
              else
                 write(stdo,*) 'ERROR in camera module:'
                 write(stdo,*) 'Do not know tracemode = ',camera_tracemode
                 stop
              endif
              endif
              endif
           else
              !
              ! Aligned grains: thermal polarized emission. First order integration
              ! using a special-purpose routine from the polarization_module.f90
              !
              if(camera_tracemode.ne.1) then
                 write(stdo,*) 'ERROR: When using aligned grains you cannot use ', &
                      'any other camera_tracemode than 1. Sorry...'
                 stop
              endif
              !
              ! Only do RT if iray_index.gt.0 (i.e. if we are inside a cell)
              !
              if(ray_index.gt.0) then
                 !
                 ! Get the src and alp values. Note that sources_get_src_alp() 
                 ! knows itself that thermal dust emission as well as 
                 ! all dust opacities have to be skipped because it checks the
                 ! alignment_mode flag.
                 !
                 call sources_get_src_alp(inu0,inu1,nrfreq,src,alp,camera_stokesvector)
                 !
                 ! Now call the first order integration routine that takes
                 ! care of the alignment effects
                 !
                 call pol_integrate_rt_aligned(intensity,camera_dir,camera_svec,  &
                                     grainalign_dir(:,ray_index),                 &
                                     grainalign_eff(ray_index),inu0,inu1,src,alp, &
                                     dustdens(:,ray_index),dusttemp(:,ray_index), &
                                     ray_ds)
              endif
           endif
        endif
     elseif(camera_incl_stars.ne.0) then
        !
        ! Special situation: we are inside a star.
        ! So set the intensity to that of the star.
        !
        do inu=inu0,inu1
           intensity(inu,1) = find_starlight_interpol(camera_frequencies(inu), &
                                                      istar_loc)
        enddo
        if(camera_stokesvector) then
           do inu=inu0,inu1
              intensity(inu,2:4) = 0.d0
           enddo
        endif
        !
     endif
     !
     ! Decrease ray_dsend
     !
     ray_dsend = ray_dsend - ray_ds
     !
     ! Now make next cell the current cell
     !
     ray_index = ray_indexnext
     !
     ! Do the same for the pointers.
     ! This is grid type dependent.
     !
     if(igrid_type.lt.100) then
        !
        ! AMR type grid
        !
        if(ray_index.gt.0) then
           !
           ! We are in a cell
           !
           if(amr_tree_present) then
              if(.not.((igrid_coord.lt.100).and.amrray_leaf_flat_ready.and.(.not.camera_secondorder).and.sources_cache_active)) then
                 if(associated(amrray_nextcell)) then
                    amrray_cell => amrray_nextcell
                 else
                    amrray_cell => amr_index_to_leaf(ray_index)%link
                 endif
              endif
           else
              if(amrray_ix_next.gt.0) then
                 amrray_ix_curr = amrray_ix_next
                 amrray_iy_curr = amrray_iy_next
                 amrray_iz_curr = amrray_iz_next
              else
                 call amr_regular_get_ixyz(ray_index,amrray_ix_curr,amrray_iy_curr,amrray_iz_curr)
              endif
           endif
        else
           nullify(amrray_cell)
           amrray_ix_curr = -1
           amrray_iy_curr = -1
           amrray_iz_curr = -1
        endif
     else
        write(stdo,*) 'ERROR: This grid type not yet implemented'
        stop
     endif
     !
  enddo
  !
  ! Return the smallest cell size we encountered
  !
  if(do_celldxmin) then
     if(igrid_type.lt.100) then 
        if(igrid_coord.lt.100) then
           celldxmin = dx_base / dble(ishft(1,deepestlevel))
        endif
     else
        write(stdo,*) 'SORRY: Delaunay or Voronoi grids not yet implemented'
        stop
     endif
  endif
  !
end subroutine camera_serial_raytrace


!-------------------------------------------------------------------------
!             COMPUTE AVERAGE INTENSITY IN A SINGLE PIXEL, 
!                WITH POSSIBLE RECURSIVE SUB-PIXELING
!-------------------------------------------------------------------------
recursive subroutine camera_compute_one_pixel(nrfreq,inu0,inu1,px,py,pdx,pdy,  &
                                              nrrefine,intensity,istar,        &
                                              npixtot_io,npixfine_io)
  implicit none
  integer :: nrfreq,istar
  double precision :: intensity(nrfreq,1:4)
  integer, optional, intent(inout) :: npixtot_io,npixfine_io
  double precision, allocatable :: intensdum(:,:)
  double precision, allocatable :: intensdum2(:,:)
  double precision :: px,py,pdx,pdy
  double precision :: x1,y1,dx1,dy1
  double precision :: x,y,z,dirx,diry,dirz,distance
  double precision :: celldxmin,dum1,factor,rmin,sub_thresh
  integer :: nrrefine,idum,inu0,inu1,inu,ns,istar1,is
  logical :: flag,todo,donerefine,need_dx
  !
  ! Check
  !
  if(abs(pdx-pdy).gt.1.d-6*(pdx+pdy)) then
     write(stdo,*) 'ERROR in camera module: Non-square pixels not allowed.'
     write(stdo,*) '  pdx = ',pdx,', pdy = ' ,pdy
     stop
  endif
  if(nrfreq.ne.camera_nrfreq) stop 3345
  !
  ! For diagnostics only: write out (if requested) the position of this pixel
  !
  if(camera_diagnostics_subpix) then
     write(10,30) px,py,pdx,pdy
30   format(4(E17.10,1X))
  endif
  !
  ! Find the starting point and direction of this ray
  !
  call camera_set_ray(px,py,x,y,z,dirx,diry,dirz,distance)
  !
  ! Reset intensity
  ! 
  if(incl_extlum.eq.0) then
     if(camera_stokesvector) then
        intensity(inu0:inu1,1:4) = 0.d0
     else
        intensity(inu0:inu1,1) = 0.d0
     endif
  else
     do inu=inu0,inu1
        intensity(inu,1)   = find_extlumintens_interpol(camera_frequencies(inu))
        if(camera_stokesvector) intensity(inu,2:4) = 0.d0
     enddo
  endif
  !
  ! Reset flag
  !
  donerefine = .false.
  !
  ! Call the ray-tracer (skip celldxmin if nrrefine<=0; early-abort if nrrefine>0)
  !
  need_dx = (camera_nrrefine.gt.0)
  if(nrrefine.gt.0) then
     sub_thresh = max(pdx,pdy)
  else
     sub_thresh = -1.d0
  endif
  call camera_serial_raytrace(nrfreq,inu0,inu1,x,y,z,dirx,diry,dirz,distance, &
                              celldxmin,intensity,need_celldxmin=need_dx,     &
                              subpix_thresh=sub_thresh)
  !
  ! Increase the counter (thread-local when npixtot_io present)
  !
  if(present(npixtot_io)) then
     npixtot_io = npixtot_io + 1
  else
     !$OMP ATOMIC UPDATE
     camera_subpixeling_npixtot = camera_subpixeling_npixtot + 1
  endif
  !
  ! Check if we need to refine our pixel
  !
  if(need_dx.and.(max(pdx,pdy).gt.celldxmin*camera_refine_criterion)) then
     !
     ! Are we still allowed to refine?
     !
     if(nrrefine.gt.0) then
        !
        ! OK, we drop the above computed intensity and instead create
        ! four recursive new calls to camera_compute_one_pixel
        !
        allocate(intensdum(1:nrfreq,1:4))
        idum = nrrefine-1
        dx1  = 0.5d0*pdx
        dy1  = 0.5d0*pdy
        if(camera_stokesvector) then
           intensity(inu0:inu1,1:4) = 0.d0
        else
           intensity(inu0:inu1,1) = 0.d0
        endif
        !
        x1   = px-0.25d0*pdx
        y1   = py-0.25d0*pdy
        call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar, &
                                      npixtot_io,npixfine_io)
        if(camera_stokesvector) then
           intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
        else
           intensity(inu0:inu1,1)   = intensity(inu0:inu1,1)   + intensdum(inu0:inu1,1)
        endif
        !
        x1   = px+0.25d0*pdx
        y1   = py-0.25d0*pdy
        call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar, &
                                      npixtot_io,npixfine_io)
        if(camera_stokesvector) then
           intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
        else
           intensity(inu0:inu1,1)   = intensity(inu0:inu1,1)   + intensdum(inu0:inu1,1)
        endif
        !
        x1   = px-0.25d0*pdx
        y1   = py+0.25d0*pdy
        call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar, &
                                      npixtot_io,npixfine_io)
        if(camera_stokesvector) then
           intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
        else
           intensity(inu0:inu1,1)   = intensity(inu0:inu1,1)   + intensdum(inu0:inu1,1)
        endif
        !
        x1   = px+0.25d0*pdx
        y1   = py+0.25d0*pdy
        call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar, &
                                      npixtot_io,npixfine_io)
        if(camera_stokesvector) then
           intensity(inu0:inu1,1:4) = (intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)) * 0.25d0
        else
           intensity(inu0:inu1,1)   = (intensity(inu0:inu1,1)   + intensdum(inu0:inu1,1))   * 0.25d0
        endif
        deallocate(intensdum)
        donerefine = .true.
     else
        !
        ! Need to refine, but not allowed. We must warn that our resolving
        ! power is simply not sufficient.
        !
        !$OMP ATOMIC WRITE
        camera_warn_resolution = .true.
     endif
  else
     !
     ! No refinement was done, so this pixel also counts as a "fine" pixel
     !
     if(present(npixfine_io)) then
        npixfine_io = npixfine_io + 1
     else
        !$OMP ATOMIC UPDATE
        camera_subpixeling_npixfine = camera_subpixeling_npixfine + 1
     endif
  endif
  !
  ! Include stellar spheres
  !
  if(star_sphere.and.(.not.donerefine)) then
     !
     ! If the stars are spheres, we have to do a check if we should
     ! continue to refine
     !
     if((camera_incl_stars.eq.1).and.(istar.ne.0)) then
        if(istar.gt.0) then
           !
           ! There is precisely 1 star that contributes to this pixel
           !
           todo = .true.
           !
           ! Check if the current pixel size is already small enough.
           ! If yes, then don't continue
           !
           if(max(pdx,pdy).le.2.d0*star_r(istar)/camera_starsphere_nrpix) then
              todo = .false.
           endif
           !
           ! Check if this star is entirely inside this pixel, which
           ! would make the calculation easier. But only do this if
           ! fluxcons is not on.
           !
           if(todo.and.(nrrefine.lt.0)) then
              !
              ! Check if sphere entirely inside pixel
              !
              flag = camera_check_starsphere_in_pixel(istar,px,py,pdx,pdy,.true.)
              if(flag) then
                 !
                 ! Yes! The star lies entirely inside this pixel, and 
                 ! flux conservation is not strict, so we can now treat
                 ! this star as a point source.
                 !
                 ! Set the starting position and direction of the ray, as well as
                 ! the location in the image
                 !
                 call camera_set_ray_stars_pntsrc(istar,x,y,z,dirx,diry,dirz,px,py,distance)
                 !
                 ! Set the intensity to the stellar spectrum
                 ! 
                 allocate(intensdum(1:nrfreq,1:4))
                 do inu=inu0,inu1
                    intensdum(inu,1) =                                          &
                         find_starlight_interpol(camera_frequencies(inu),istar)
                    intensdum(inu,2:4) = 0.d0
                 enddo
                 !
                 ! Do ray tracing
                 !
                 call camera_serial_raytrace(camera_nrfreq,inu0,inu1,        &
                                             x,y,z,dirx,diry,dirz,distance,  &
                                             dum1,intensdum,need_celldxmin=.false.)
                 !
                 ! Compute the ratio starsurface / pixelsurface
                 !
                 if(camera_localobserver) then
                    stop 7390
                    !                factor = pi*(star_r(istar)/distance)**2 / (pdx*pdy)
                 else
                    factor = pi*star_r(istar)**2 / (pdx*pdy)
                 endif
                 !
                 ! Now modify the intensity of the pixel to include the star
                 !
                 intensity(inu0:inu1,1:4) =                          &
                      (1.d0-factor) * intensity(inu0:inu1,1:4) +     &  
                      factor * intensdum(inu0:inu1,1:4)
                 deallocate(intensdum)
                 !
                 ! Signal that we are done
                 !
                 todo = .false.
              endif
           endif
           !
           ! If we are not yet done, we need to find which of the 2x2 
           ! sub-pixels have to be refined
           !
           if(todo) then
              !
              ! Reset some stuff
              !
              allocate(intensdum(1:nrfreq,1:4),intensdum2(1:nrfreq,1:4))
              factor = 1.d0
              intensdum2(inu0:inu1,1:4) = intensity(inu0:inu1,1:4)
              dx1  = 0.5d0*pdx
              dy1  = 0.5d0*pdy
              intensity(inu0:inu1,1:4) = 0.d0
              !
              ! Pixel 1,1
              !
              x1   = px-0.25d0*pdx
              y1   = py-0.25d0*pdy
              flag = camera_check_starsphere_in_pixel(istar,x1,y1,dx1,dy1,.false.)
              if(flag) then
                 call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar, &
                                               npixtot_io,npixfine_io)
                 intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
                 factor = factor - 0.25d0
              endif
              !
              ! Pixel 2,1
              !
              x1   = px+0.25d0*pdx
              y1   = py-0.25d0*pdy
              flag = camera_check_starsphere_in_pixel(istar,x1,y1,dx1,dy1,.false.)
              if(flag) then
                 call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar, &
                                               npixtot_io,npixfine_io)
                 intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
                 factor = factor - 0.25d0
              endif
              !
              ! Pixel 1,2
              !
              x1   = px-0.25d0*pdx
              y1   = py+0.25d0*pdy
              flag = camera_check_starsphere_in_pixel(istar,x1,y1,dx1,dy1,.false.)
              if(flag) then
                 call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar, &
                                               npixtot_io,npixfine_io)
                 intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
                 factor = factor - 0.25d0
              endif
              !
              ! Pixel 2,2
              !
              x1   = px+0.25d0*pdx
              y1   = py+0.25d0*pdy
              flag = camera_check_starsphere_in_pixel(istar,x1,y1,dx1,dy1,.false.)
              if(flag) then
                 call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar, &
                                               npixtot_io,npixfine_io)
                 intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
                 factor = factor - 0.25d0
              endif
              !
              intensity(inu0:inu1,1:4) = factor * intensdum2(inu0:inu1,1:4) +    &
                                     intensity(inu0:inu1,1:4) * 0.25d0
              deallocate(intensdum,intensdum2)
              !
           endif
        elseif(istar.le.-1) then
           !
           ! We don't know how many stars. We have to count.
           !
           ns = 0
           istar1 = 0
           rmin = 1d99
           do is=1,nstars
              flag = camera_check_starsphere_in_pixel(is,px,py,pdx,pdy,.false.)
              if(flag) then
                 ns = ns + 1
                 if(star_r(is).lt.rmin) then
                    istar1 = is
                    rmin = star_r(is)
                 endif
              endif
           enddo
           !
           ! Check if we still have to refine even if we have one or multiple
           ! stars
           !
           if(max(pdx,pdy).gt.2.d0*rmin/camera_starsphere_nrpix) then
              !
              ! Yes, we have to refine
              !
              if(ns.eq.1) then
                 !
                 ! If there is one star, then redo this pixel with istar=istar1
                 !
                 allocate(intensdum(1:nrfreq,1:4))
                 idum = nrrefine
                 call camera_compute_one_pixel(nrfreq,inu0,inu1,px,py,pdx,pdy,idum,intensdum,istar1, &
                                               npixtot_io,npixfine_io)
                 intensity(inu0:inu1,1:4) = intensdum(inu0:inu1,1:4)
                 deallocate(intensdum)
              elseif(ns.gt.1) then
                 !
                 ! More than one star. Refine.
                 !
                 allocate(intensdum(1:nrfreq,1:4))
                 dx1  = 0.5d0*pdx
                 dy1  = 0.5d0*pdy
                 intensity(inu0:inu1,1:4) = 0.d0
                 !
                 ! Pixel 1,1
                 !
                 x1   = px-0.25d0*pdx
                 y1   = py-0.25d0*pdy
                 istar1 = -1
                 call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar1, &
                                               npixtot_io,npixfine_io)
                 intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
                 !
                 ! Pixel 2,1
                 !
                 x1   = px+0.25d0*pdx
                 y1   = py-0.25d0*pdy
                 istar1 = -1
                 call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar1, &
                                               npixtot_io,npixfine_io)
                 intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
                 !
                 ! Pixel 1,2
                 !
                 x1   = px-0.25d0*pdx
                 y1   = py+0.25d0*pdy
                 istar1 = -1
                 call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar1, &
                                               npixtot_io,npixfine_io)
                 intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
                 !
                 ! Pixel 2,2
                 !
                 x1   = px+0.25d0*pdx
                 y1   = py+0.25d0*pdy
                 istar1 = -1
                 call camera_compute_one_pixel(nrfreq,inu0,inu1,x1,y1,dx1,dy1,idum,intensdum,istar1, &
                                               npixtot_io,npixfine_io)
                 intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) + intensdum(inu0:inu1,1:4)
                 !
                 ! Finalize
                 !
                 intensity(inu0:inu1,1:4) = intensity(inu0:inu1,1:4) * 0.25d0
                 deallocate(intensdum)
                 !
              endif
           endif
        endif
     endif
  endif
  !
end subroutine camera_compute_one_pixel


!-------------------------------------------------------------------------
!                   CHECK IF A STAR SPHERE IS INSIDE PIXEL
!-------------------------------------------------------------------------
function camera_check_starsphere_in_pixel(istar,px,py,dx,dy,inside)
  implicit none
  logical :: camera_check_starsphere_in_pixel,inside
  integer :: istar
  double precision :: x,y,z,dirx,diry,dirz,px,py,distance,pxs,pys,dx,dy,rs
  rs = star_r(istar)
  call camera_set_ray_stars_pntsrc(istar,x,y,z,dirx,diry,dirz,pxs,pys,distance)
  if(inside) then
     !
     ! Check if stellar disc is entirely inside this pixel (ignore the
     ! roundness)
     !
     if((pxs.gt.px-0.5d0*dx+rs).and.(pxs.lt.px+0.5d0*dx-rs).and. &
          (pys.gt.py-0.5d0*dy+rs).and.(pys.lt.py+0.5d0*dy-rs)) then
        camera_check_starsphere_in_pixel = .true.
     else
        camera_check_starsphere_in_pixel = .false.
     endif
  else
     !
     ! Check if stellar disc can contribute to this pixel (ignore the
     ! roundness)
     !
     if((pxs.gt.px-0.5d0*dx-rs).and.(pxs.lt.px+0.5d0*dx+rs).and. &
          (pys.gt.py-0.5d0*dy-rs).and.(pys.lt.py+0.5d0*dy+rs)) then
        camera_check_starsphere_in_pixel = .true.
     else
        camera_check_starsphere_in_pixel = .false.
     endif
  endif
  return
end function camera_check_starsphere_in_pixel



!-------------------------------------------------------------------------
!                         MAKE A RECTANGULAR IMAGE
!
! If img=0, then do just one image. If img>0, then use vantage point
!    settings and pointing settings from the multiple-images settings
!    array, entry number img. This allows you to make an entire movie
!    of viewing the object under different vantage points all at once.
!    Though for each of these images (each may have multiple wavelengths,
!    se above), you must call camera_make_rect_image separately, and
!    save the image separately. 
!
!-------------------------------------------------------------------------
subroutine camera_make_rect_image(img,tausurf)
  use amr_module
  implicit none
  double precision :: x,y,z,dxx,dyy,dzz,px,py
  integer :: inu,img,ix,iy,idxx,idxy,istar,ierr,inu0,inu1,ierror,ispec
  double precision :: pdx,pdy,dz,d2,d3,factor,celldxmin,quvsq
  double precision :: dirx,diry,dirz,distance,xbk,ybk,zbk,svcx,svcy,svcz
  logical :: domc,dotausurf
  logical, optional :: tausurf
  character*80 :: strint
  integer :: iact,icnt,ilinesub
  logical :: redo
  !
  ! If "tausurf" is set, then the purpose of this subroutine
  ! changes from being an imager to being a "tau=1 surface finder".
  ! Default is .false.
  !
  dotausurf = .false.
  if(present(tausurf)) then
     dotausurf = tausurf
  endif
  !
  ! If camera_diagnostics_subpix.eq..true. then we will make
  ! a dump of the subpixeling diagnostics, so that the user can see
  ! from the file "subpixeling_diagnostics.out" where the (sub-)pixels
  ! are put.
  !
  if(camera_diagnostics_subpix) then
     write(stdo,*) 'Writing out subpixeling diagnostics to subpixeling_diagnostics.out'
     open(unit=10,file='subpixeling_diagnostics.out')
  endif
  !
  ! Local observer mode is incompatible with 1-D plane-parallel
  ! or 2-D pencil-parallel modes
  !
  if(camera_localobserver) then
     if(igrid_coord.eq.10) then 
        write(stdo,*) 'ERROR: In 1-D plane-parallel mode, no local observer is allowed.'
        stop
     endif
     if(igrid_coord.eq.20) then
        write(stdo,*) 'ERROR: In 2-D pencil-parallel mode, no local observer is allowed.'
        stop
     endif
  endif
  !
  ! If we have 1-D plane-parallel or 2-D pencil-parallel modes, we
  ! switch off the sub-pixeling. For 1-D this is not necessary anyway.
  ! For 2-D it might still be necessary, but we will leave it to the
  ! user to do it by hand - we'll warn.
  !
  if(igrid_coord.eq.10) then
     camera_nrrefine = -1
  endif
  if(igrid_coord.eq.20) then
     if(camera_nrrefine.gt.0) then
        write(stdo,*) 'WARNING: When using 2-D pencil-parallel coordinates,'
        write(stdo,*) '         RADMC-3D does not provide an automatic'
        write(stdo,*) '         subpixeling method (yet). In order to '
        write(stdo,*) '         ensure flux conservation you must take'
        write(stdo,*) '         care yourself to have enough resolution'
        write(stdo,*) '         to resolve all scales in the y-z plane.'
        write(stdo,*) '         In other words, we now switch to nofluxcons.'
     endif
     camera_nrrefine = -1
  endif
  !
  ! If we have 1-D plane-parallel mode, then we always do just a 1x1
  ! pixel image (it's useless to do more pixels)
  !
  if(igrid_coord.eq.10) then
     camera_image_nx = 1
     camera_image_ny = 1
  endif
  !
  ! If we have 2-D pencil-parallel mode, then we always do just a 1xN
  ! pixel image (it's useless to do more pixels)
  !
  if(igrid_coord.eq.20) then
     camera_image_nx = 1
  endif
  !
  ! Since we have two very different modes of observation (one with the 
  ! observer at infinity, in which the image sizes are specified in cm,
  ! and one with the observer local, in which the image sizes are specified
  ! in radians), we must do some checks for self-consistency, because
  ! the user may easily have forgotten to specify something.
  !
  if(img.eq.0) then
     if(camera_localobserver) then
        if(camera_image_halfsize_x.gt.10.d0) then
           write(stdo,*) 'ERROR in camera module: You have chosen the local observer perspective,'
           write(stdo,*) '      but the image size is still specified in cm instead of radian.'
           stop
        endif
        if((abs(camera_observer_position(1)).ge.1d90).or. &
             (abs(camera_observer_position(2)).ge.1d90).or. &
             (abs(camera_observer_position(3)).ge.1d90)) then
           write(stdo,*) 'ERROR in camera module: You have chosen the local observer perspective,'
           write(stdo,*) '      but you have not yet specified the 3-D position of the observer.'
           stop
        endif
     else
        if((igrid_coord.ne.10).and.(igrid_coord.ne.20)) then
           if(camera_image_halfsize_x.lt.10.d0) then
              write(stdo,*) 'ERROR in camera module: You have chosen the observer at infinity perspective,'
              write(stdo,*) '      but the image size is still specified in radian instead of cm (or AU or pc).'
              stop
           endif
        endif
     endif
  endif
  !
  ! Also let the Monte Carlo module know what mode we have (local observer
  ! or not)
  !
  mcscat_localobserver = camera_localobserver
  if(mcscat_localobserver) then
     mcscat_localobs_pos(1:3) = camera_observer_position(1:3)
  endif
  !
  ! If the dust emission is included, then make sure the dust data,
  ! density and temperature are read. If yes, do not read again.
  !
  if(rt_incl_dust) then
     call read_dustdata(1)
     call read_dust_density(1)
     call read_dust_temperature(1)
     if(alignment_mode.ne.0) then
        call aligned_grains_init(1)
     endif
  endif
  !
  ! If line emission is included, then make sure the line data are
  ! read. If yes, then do not read it again.
  !
  if(rt_incl_lines) then
     call read_lines_all(1)
  endif
  !
  ! Do a check
  !
  if(rt_incl_lines.and.(lines_maxshift.le.0.d0)) then
     write(stdo,*) 'INTERNAL ERROR in lines: lines_maxshift variable not set'
     stop
  endif
  !
  ! If gas continuum is included, then make sure the gas continuum
  ! data are read. If yes, then do not read it again.
  !
  if(rt_incl_gascont) then
     call gascont_init(1)
  endif
  !
  ! If lines are active, and if the level populations are to be calculated
  ! beforehand and stored in the big array, then compute them now, if not
  ! already done. 
  !
  ! Note: it only stores those levels which are selected in the "subset"
  ! (see lines_module.f90). The idea of the subset is that to save memory
  ! you may not want to store all level populations.  Example: A molecule
  ! may have 30 relevant levels. If you need to store all populations
  ! globally, then you need 30 x 8 bytes x nrcells of memory. For large
  ! grids that could be very much. If, however, you wish to only model one
  ! of the lines, then only 2 level populations have to be stored at each
  ! point (the upper and the lower level belonging to that line). If you
  ! select these 2 levels as your "subset" then only these 2 levels will be
  ! stored in the global lines_levelpop() array, saving a lot of memory. For
  ! the LVG method all levels are needed *locally* to compute the
  ! populations, but once these populations are computed, only the 2
  ! relevant ones are then stored in the *global* array lines_levelpop().
  !
  ! You can select this subset manually (in the lines.inp file) or
  ! automatically (by calling the subroutine
  ! lines_automatic_subset_selection() in the lines_module.f90).  The latter
  ! is done just above here.
  !
  if(rt_incl_lines) then
     if((lines_mode.ge.1).and.(lines_mode.le.9)) then
        !
        ! Level subset selection
        !
        if(lines_autosubset) then
           !
           ! If requested, do an automatic subset selection of the
           ! molecular levels
           ! 
           call lines_automatic_subset_selection(camera_nrfreq,     &
                camera_frequencies,1,camera_nrfreq,lines_maxshift,  &
                redo)
           !
           ! Now force a recomputation of the populations, unless
           ! "redo" is .false., meaning that we have the same
           ! levels as before (and thus the population as computed
           ! before must be still correct). Note that if there
           ! exists no lines_levelpop() array, then redo will also
           ! be .true.
           !
           if(redo) then
              iact=2
           else
              iact=1
           endif
           call lines_compute_and_store_local_populations(iact)
        else
           !
           ! Subset is not automatically selected. So either it has
           ! been selected manually or not at all (in which case the
           ! "subset" is the full set of levels).
           !
           write(stdo,*) 'Will store level populations for all levels or ',   &
                'for a manually (in lines.inp) selected subset of levels.'
           !
           ! Now compute the populations only if they have not yet been
           ! computed. If the lines_popul() array is present, we know that
           ! it contains the correct populations, because the subset
           ! is fixed by the user (or is the complete set). 
           !
           call lines_compute_and_store_local_populations(1)
           !
        endif
     endif
  endif
  !
  ! Do the initializing of the camera
  !
  call camera_init()
  !
  ! If tau surface mode, then allocate the following arrays, too.
  ! These give back the 3-D positions of the points on the tau surface.
  ! The projected position is put into the camera_rect_image_iquv() array.
  !
  if(dotausurf) then
     if(allocated(camera_tausurface_z)) deallocate(camera_tausurface_z)
     if(allocated(camera_tausurface_y)) deallocate(camera_tausurface_y)
     if(allocated(camera_tausurface_x)) deallocate(camera_tausurface_x)
     allocate(camera_tausurface_x(1:camera_image_nx,1:camera_image_ny,1:camera_nrfreq))
     allocate(camera_tausurface_y(1:camera_image_nx,1:camera_image_ny,1:camera_nrfreq))
     allocate(camera_tausurface_z(1:camera_image_nx,1:camera_image_ny,1:camera_nrfreq))
  endif
  !
  ! Warnings
  !
  if(rt_incl_lines.and.(lines_mode.lt.0).and.(scattering_mode.ne.0)) then
     write(stdo,*) 'WARNING: Using dust scattering AND line transfer with '
     write(stdo,*) '         on-the-fly level population determination can'
     write(stdo,*) '         make RADMC-3D very slow, because dust scattering'
     write(stdo,*) '         means that the transfer must be done freq-by-freq,'
     write(stdo,*) '         and thus the populations must be recalculated'
     write(stdo,*) '         at each freq, which is slowing down the code.'
     write(stdo,*) '         Various possible solutions:'
     write(stdo,*) '          1. If possible, switch off dust scattering'
     write(stdo,*) '             (for instance for far-IR or mm wavelengths)'
     write(stdo,*) '             by setting scattering_mode_max=0 in radmc3d.inp'
     write(stdo,*) '          2. Use not-on-the-fly populations (lines_mode>0)'
     write(stdo,*) '             [at the moment this mode is still in prep]'
  endif
  !
  ! Check
  !
  if(camera_nrfreq.lt.1) then
     write(stdo,*) 'ERROR in camera module: camera frequency array'
     write(stdo,*) '      not set when calling camera_make_rect_image()'
     stop
  endif
  if((camera_image_nx.le.0).or.(camera_image_ny.le.0)) then
     write(stdo,*) 'ERROR in camera module: must have >=1 values for'
     write(stdo,*) '    camera_image_nx and camera_image_ny'
     stop
  endif
  if((camera_refine_criterion.le.0.d0).and.(camera_nrrefine.gt.0)) then
     write(stdo,*) 'ERROR in camera module: must set the camera_refine_criterion'
     write(stdo,*) '      when making flux-conserving images.'
     stop
  endif
  if(img.gt.0) then
     if(.not.allocated(cameras_pt_pos)) then
        write(stdo,*) 'ERROR in camera module: multiple image arrays not'
        write(stdo,*) '      yet allocated.'
        stop
     endif
     if(img.gt.cameras_nr_images) then
        write(stdo,*) 'ERROR in camera module: asked to make image nr ',img,&
             ' but that is beyond cameras_nr_images.'
        stop
     endif
  endif
  !
  ! If using multiple images, then we copy all the info to the relevant
  ! arrays here.
  !
  if(img.gt.0) then
     !
     ! Get the data from the movie arrays, and perform some basic
     ! checks.
     !
     camera_pointing_position(1:3)   = cameras_pt_pos(1:3,img)    
     camera_image_halfsize_x         = cameras_img_hs_x(img)    
     camera_image_halfsize_y         = cameras_img_hs_y(img)    
     camera_zoomcenter_x             = cameras_zmc_x(img)
     camera_zoomcenter_y             = cameras_zmc_y(img)
     camera_pointing_degr_posang     = cameras_pt_degr_pa(img)  
     if(camera_localobserver) then
        camera_observer_position(1:3)   = cameras_obs_pos(1:3,img)   
        if((camera_image_halfsize_x.gt.10.d0).or. &
           (camera_image_halfsize_y.gt.10.d0)) then
           write(stdo,*) 'ERROR in camera module: You have chosen the local observer perspective,'
           write(stdo,*) '      but the image size is still specified in cm instead of radian.'
           stop
        endif
     else
        camera_observer_degr_theta      = cameras_obs_degr_th(img) 
        camera_observer_degr_phi        = cameras_obs_degr_ph(img) 
        if((camera_image_halfsize_x.lt.10.d0).or. &
           (camera_image_halfsize_y.lt.10.d0)) then
           write(stdo,*) 'ERROR in camera module: You have chosen the observer at infinity perspective,'
           write(stdo,*) '      but the image size is still specified in radian instead of cm (or AU or pc).'
           stop
        endif
     endif
  endif
  !
  ! Check
  !
  if((camera_image_halfsize_x.le.0.d0).or.(camera_image_halfsize_y.le.0.d0)) then
     write(stdo,*) 'ERROR in camera module: zero image scale'
     stop
  endif
  !
  ! For now the flux-conserving ray-tracing is not yet implemented for
  ! local-observer perspective
  !
  if(camera_localobserver) then
     if(camera_nrrefine.gt.0) then
        write(stdo,*) 'ERROR: For the local observer viewing mode the '
        write(stdo,*) '       flux-conserving ray-tracing is not yet available.'
        stop
     endif
  endif
  !
  ! Pre-compute cosines and sines
  !
  if(camera_localobserver) then
     !
     ! For the local perspective view the angles must first be calculated
     !
     camera_pointing_cos_posang  = cos(camera_pointing_degr_posang*pi/180.)
     camera_pointing_sin_posang  = sin(camera_pointing_degr_posang*pi/180.)
     dxx = camera_pointing_position(1) - camera_observer_position(1)
     dyy = camera_pointing_position(2) - camera_observer_position(2)
     dzz = camera_pointing_position(3) - camera_observer_position(3)
     d3 = sqrt( dxx**2 + dyy**2 + dzz**2 )
     d2 = sqrt( dxx**2 + dyy**2 )
     if(d3.eq.0.d0) then
        write(stdo,*) 'ERROR in camera module: observer and pointing positions'
        write(stdo,*) '      are identical. Cannot computing pointing direction.'
        stop
     endif
     camera_observer_sin_theta   = d2/d3
     camera_observer_cos_theta   = sqrt(1.d0-camera_observer_sin_theta**2)
     if(camera_observer_position(3).lt.camera_pointing_position(3)) then
        camera_observer_cos_theta   = -camera_observer_cos_theta
     endif
     if(d2.gt.0.d0) then
        camera_observer_sin_phi     = dxx/d2
        camera_observer_cos_phi     = dyy/d2
     else
        camera_observer_sin_phi     = 0.d0
        camera_observer_cos_phi     = 1.d0
     endif
  else
     !
     ! For the camera-at-infinity view the angles are given and the
     ! cos and sin can be calculated easily
     !
     camera_pointing_cos_posang  = cos(camera_pointing_degr_posang*pi/180.)
     camera_pointing_sin_posang  = sin(camera_pointing_degr_posang*pi/180.)
     camera_observer_cos_theta   = cos(camera_observer_degr_theta*pi/180.)
     ! Keep edge-on rays on the equator when the theta lookup rounds to pi/2.
     if(igrid_coord.ge.100 .and. igrid_coord.lt.200 .and. abs(camera_observer_degr_theta).eq.90.d0) &
          camera_observer_cos_theta = 0.d0
     camera_observer_sin_theta   = sin(camera_observer_degr_theta*pi/180.)
     camera_observer_cos_phi     = cos(camera_observer_degr_phi*pi/180.)
     camera_observer_sin_phi     = sin(camera_observer_degr_phi*pi/180.)
  endif
  !
  ! For now we do not allow local observer if scattering is switched on
  !
  if((scattering_mode.gt.0).and.camera_localobserver) then
     write(stdo,*) 'ERROR: Monte Carlo scattering not yet implemented with local observer...'
     stop
  endif
  !
  ! For now we do not allow multiple vantage points
  !
  if(mcscat_nrdirs.gt.1) then
     write(stdo,*) 'ERROR: Multiple vantage points is not yet allowed in this version!'
     stop
  endif
  !
  ! Check if we need to (re)do the one-frequency scattering Monte Carlo simulation
  !
  domc = .false.
  if(scattering_mode.ge.1) then
     !
     ! For now scattering is not allowed in local observer mode
     !
     if(camera_localobserver) then
        write(stdo,*) 'ERROR: At the moment scattering is not'
        write(stdo,*) '       allowed for local observer mode.'
        stop
     endif
     !
     ! Compute the direction vector of the observer. Start with (0,0,1).
     ! Actually this is only necessary for scattering_mode.ge.2, but alas.
     !
     dirx = 0.d0
     diry = 0.d0
     dirz = 1.d0
     !
     ! A rotation in the y,z plane, i.e. going from pole-on
     ! to more face-on (if a disk is assumed to be present in the x-y plane)
     !
     ybk  = diry
     zbk  = dirz
     diry = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
     dirz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
     !
     ! Then a rotation in the x,y plane, rotating horizontally around
     ! the object. If the camera looks toward the object, then the
     ! camera now moves to the left (clockwise around the object).
     !
     xbk  = dirx
     ybk  = diry
     dirx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
     diry =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
     !
     ! Checks
     !
     if(abs(dirx**2+diry**2+dirz**2-1.d0).gt.1d-6) then
        write(stdo,*) 'ERROR in camera module: direction vector not OK.'
        write(stdo,*) dirx,diry,dirz
        stop
     endif
     !
     ! Compute the S-vector of observer for polarization. Start with (0,1,0).
     ! Actually this is only necessary for scattering_mode.ge.4, but it
     ! never hurts.
     !
     svcx = 0.d0
     svcy = 1.d0
     svcz = 0.d0
     !
     ! Rotate camera along its axis 
     !
     ! Note that the camera is rotated in clockwise direction, so any
     ! image is rotated in counter-clockwise direction on the CCD
     !
     xbk  = svcx
     ybk  = svcy
     svcx = camera_pointing_cos_posang * xbk + camera_pointing_sin_posang * ybk
     svcy =-camera_pointing_sin_posang * xbk + camera_pointing_cos_posang * ybk
     !
     ! Then a rotation in the y,z plane, i.e. going from pole-on
     ! to more face-on (if a disk is assumed to be present in the x-y plane)
     !
     ybk  = svcy
     zbk  = svcz
     svcy = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
     svcz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
     !
     ! Then a rotation in the x,y plane, rotating horizontally around
     ! the object. If the camera looks toward the object, then the
     ! camera now moves to the left (clockwise around the object).
     !
     xbk  = svcx
     ybk  = svcy
     svcx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
     svcy =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
     !
     ! Checks
     !
     if(abs(svcx**2+svcy**2+svcz**2-1.d0).gt.1d-6) then
        write(stdo,*) 'ERROR in camera module: S-vector not OK.'
        write(stdo,*) svcx,svcy,svcz
        stop
     endif
     if(abs(svcx*dirx+svcy*diry+svcz*dirz).gt.1d-6) then
        write(stdo,*) 'INTERNAL ERROR: Somehow the S-vector is not '
        write(stdo,*) '  perpendicular to the direction vector... Warn author.'
        stop
     endif
     !
     ! Some simple tests to see if a new MC calculation is necessary
     !
     if((.not.allocated(mcscat_dirs)).and.(scattering_mode.gt.1)) domc=.true.
     if(allocated(mcscat_dirs).and.(scattering_mode.eq.1)) then
        write(stdo,*) 'ERROR: if isotropic scattering is set, then do not set the mcscat_dirs(:,:) array...'
        stop
     endif
     if(mcscat_nrdirs.ne.1) domc=.true.
     if(.not.camera_scatsrc_allfreq) domc=.true.
     !
     ! Some more subtle tests to see if a new MC calculation is necessary
     !
     if(camera_scatsrc_allfreq) then
        if(mc_nrfreq.ne.camera_nrfreq) then
           domc=.true.
        else
           do inu=1,camera_nrfreq
              if(abs((camera_frequencies(inu)-mc_frequencies(inu))/   &
                     (camera_frequencies(inu)+mc_frequencies(inu))).gt.1d-10) domc=.true.
           enddo
        endif
        if(allocated(mcscat_dirs)) then
           mcscat_current_dir = 1
           if((abs(mcscat_dirs(1,mcscat_current_dir)-dirx).gt.1d-6).or.   &
              (abs(mcscat_dirs(2,mcscat_current_dir)-diry).gt.1d-6).or.   &
              (abs(mcscat_dirs(3,mcscat_current_dir)-dirz).gt.1d-6)) then
              domc=.true.
           endif
        endif
     endif
  endif
  !
  ! Prepare the direction for the scattering source function
  ! For now allow only one single direction (i.e. one single vantage point)
  !
  if(domc.and.(scattering_mode.gt.1)) then
     if((igrid_coord.ge.100).and.(amr_dim.ne.3)) then
        !
        ! Special case: 2D axisymmetric model in spherical coordinate
        ! but with full scattering mode (only possible for scattering_mode.ge.5).
        !
        if(amr_dim.eq.1) then
           write(stdo,*) 'ERROR: scattering_mode.ge.2 is incompatible with'
           write(stdo,*) '       1-D spherical coordinates.'
           stop
        endif
        if(scattering_mode.lt.5) then
           write(stdo,*) 'ERROR: scattering_mode.lt.5 is incompatible with'
           write(stdo,*) '       2-D spherical coordinates.'
           stop
        endif
        if(camera_secondorder) then
           write(stdo,*) 'ERROR: At the moment the 2-D axisymmetric full-scattering mode is not yet'
           write(stdo,*) '       compatible with second order ray-tracing... :-('
           stop
        endif
        !
        ! Switch on the special treatment
        !
        dust_2daniso = .true.
        !
        ! Extend the scattering source array to dust_2daniso_nphi + 1 phi-angle
        ! points starting with phi=0 and ending with phi=360 degrees
        !
        mcscat_nrdirs = dust_2daniso_nphi + 1
        !
        ! Make sure that the ray tracing cannot make larger steps
        ! than a maximum angle wrt the origin. Reason: for near edge-on
        ! views a ray could otherwise pass through a cell (=annulus) 
        ! almost along the annulus tube, and change phi angle too much,
        ! thereby skipping intermediate angles. That is bad for the 
        ! interpolation of the scattering source function.
        !
        if(camera_maxdphi.eq.0.d0) then
           write(stdo,*) 'WARNING: 2-D anisotropic scattering without camera_maxdphi set... Dangerous.'
        endif
        if(camera_maxdphi.gt.twopi/dust_2daniso_nphi) then
           camera_maxdphi = twopi / dust_2daniso_nphi
        endif
        if(camera_maxdphi.ge.0.5d0) camera_maxdphi=0.5d0
        !
        ! Message
        !
        write(stdo,*) 'Note: Using 2-D full-phase scattering mode. This requires a bit of extra memory.'
     else
        !
        ! Normal case (3-D)
        !
        mcscat_nrdirs = 1
     endif
     !
     ! Make the scattering direction the same as the direction of
     ! viewing. 
     ! For now allow only one single direction (i.e. one single vantage point)
     !
     ! NOTE: For 2-D axisymmetric models in spherical coordinates, we
     !       do things in a special way: we reserve mcscat_nrdirs 
     !       "directions", which are in fact all the same, but for
     !       the scattering source function we will set the scattering
     !       event at different positions. 
     !
     if(allocated(mcscat_dirs)) deallocate(mcscat_dirs)
     allocate(mcscat_dirs(1:3,1:mcscat_nrdirs),STAT=ierr)
     if(ierr.gt.0) then
        write(stdo,*) 'ERROR: Could not allocate mcscat_dirs()'
        stop
     endif
     mcscat_current_dir = 1
     mcscat_dirs(1,1:mcscat_nrdirs) = dirx
     mcscat_dirs(2,1:mcscat_nrdirs) = diry
     mcscat_dirs(3,1:mcscat_nrdirs) = dirz
     !
     ! For convenience, store this also here in the camera module
     ! (works only for a single vantage point)
     !
     camera_dir(1) = dirx
     camera_dir(2) = diry
     camera_dir(3) = dirz
     !
     ! In case you want to include polarization, we set also the
     ! S-vectors, which will be perpendicular to the direction 
     ! vector, and pointing vertically upward in the image plane.
     !
     if(allocated(mcscat_svec)) deallocate(mcscat_svec)
     allocate(mcscat_svec(1:3,1:mcscat_nrdirs),STAT=ierr)
     if(ierr.gt.0) then
        write(stdo,*) 'ERROR: Could not allocate mcscat_svec()'
        stop
     endif
     mcscat_svec(1,1:mcscat_nrdirs) = svcx
     mcscat_svec(2,1:mcscat_nrdirs) = svcy
     mcscat_svec(3,1:mcscat_nrdirs) = svcz
     !
     ! For convenience, store this also here in the camera module
     ! (works only for a single vantage point)
     !
     camera_svec(1) = svcx
     camera_svec(2) = svcy
     camera_svec(3) = svcz
     !
     ! But mirror symmetry is not allowed for anisotropic scattering
     !
     if((igrid_coord.ge.100).and.(igrid_coord.le.199)) then
        if(igrid_mirror.ne.0) then
           write(stdo,*) 'ERROR: Mirror symmetry not compatible with anisotropic scattering.'
           stop
        endif
     endif
  endif
  !
  ! Compute pixel size.
  !
  ! NOTE: For the observer-at-infinity mode this is in centimeters.
  !       For the local-observer mode this is in radian.
  !
  pdx = 2*camera_image_halfsize_x / (1.d0*camera_image_nx)
  pdy = 2*camera_image_halfsize_y / (1.d0*camera_image_ny)
  !
  ! If the tausurface mode is on, then allocate some arrays
  !
  if(dotausurf) then
     !$OMP PARALLEL
     if(allocated(camera_dstop)) deallocate(camera_dstop)
     if(allocated(camera_zstop)) deallocate(camera_zstop)
     if(allocated(camera_ystop)) deallocate(camera_ystop)
     if(allocated(camera_xstop)) deallocate(camera_xstop)
     if(allocated(camera_taustop)) deallocate(camera_taustop)
     allocate(camera_taustop(camera_nrfreq))
     allocate(camera_xstop(camera_nrfreq))
     allocate(camera_ystop(camera_nrfreq))
     allocate(camera_zstop(camera_nrfreq))
     allocate(camera_dstop(camera_nrfreq))
     !$OMP END PARALLEL
  endif
  !
  ! Invalidate cross-channel vertex cache at start of new image and prep ray basis
  !
  call sources_invalidate_vertex_cache()
  call camera_prep_ray_constants()
  !
  ! Reset flag
  !
  camera_warn_resolution = .false.
  !
  ! Message
  !
  write(stdo,*) 'Rendering image(s)...'
  !
  ! Now make the image. We can do so in two different ways. The first is to
  ! do all frequencies (wavelengths) at once. If scattering is included this
  ! requires the precomputing of the scattering source function at all
  ! wavelengths.  This can have a too large memory requirement.  The second
  ! is to do it frequency-by-frequency, and doing a MC calculation for each
  ! of them separately. That saves a lot of computer memory, so it is the
  ! preferred method for large simulations when making spectra. But it may
  ! be slower. The way to choose one or the other is with the switch called
  ! camera_scatsrc_allfreq.
  !
  if(((scattering_mode.eq.0).or.camera_scatsrc_allfreq).and.   &
      (.not.camera_secondorder)) then
     !
     ! Multi-wavelength Method 1:
     !
     ! Do all frequencies at once for each pixel. This is the preferred
     ! method for cases without scattering. With scattering this requires a
     ! lot of memory to store the scattering source function for all
     ! frequencies, so it might not be the best for that.
     !
     ! Note that at present this multi-frequency mode is not available
     ! for second order integration of the transfer equation (i.e. with
     ! the corner points). 
     !
     inu0 = 1
     inu1 = camera_nrfreq
     !
     ! Tell the ray tracer that if scattering is done, then it is done
     ! frequency dispersed
     !
     camera_mcscat_monochromatic = .false.
     !
     ! If necessary, then do the scattering source functions at all
     ! frequencies beforehand.  WARNING: This can be a very large array!
     !
     if(domc) then
        if(allocated(mc_frequencies)) deallocate(mc_frequencies)
        mc_nrfreq=camera_nrfreq
        allocate(mc_frequencies(1:mc_nrfreq),STAT=ierr)
        if(ierr.ne.0) then
           write(stdo,*) 'ERROR: Could not allocate mc_frequencies(:) array'
           stop
        endif
        mc_frequencies(:) = camera_frequencies(:)
        !
        ! Message
        !
        write(stdo,*) 'Doing scattering Monte Carlo simulation...'
        call flush(stdo)
        !
        ! Do Monte Carlo simulation
        !
        if(camera_lambda_starlight_single_scat_mode.eq.0) then
           call do_monte_carlo_scattering(rt_mcparams,ierror,do_resetseed,&
                                          scatsrc=.true.)
           write(stdo,*) 'Average number of scattering events per photon package = ', &
                      ieventcounttot/(1.d0*rt_mcparams%nphot_scat)
           !
           ! If the Monte Carlo settings are very conservative, then give a warning
           ! that you may want to change this (but at your own risk). 
           !
           if(mc_scat_maxtauabs.gt.5.d0) then
              write(stdo,*) 'Tip for speed-up: By default the settings of RADMC-3D are conservative (i.e. safe but slow).'
              write(stdo,*) '   A photon package in monochromatic Monte Carlo is only destroyed after tau_abs = ',mc_scat_maxtauabs
              write(stdo,*) '   In most cases, however, an optical depth limit of 5 is enough.'
              write(stdo,*) '   You can (though at your own risk) speed this up by adding the following line to radmc3d.inp:'
              write(stdo,*) '   mc_scat_maxtauabs = 5.d0'
           endif
        elseif(camera_lambda_starlight_single_scat_mode.eq.1) then
           call do_lambda_starlight_single_scattering(rt_mcparams,ierror,scatsrc=.true.)
        elseif(camera_lambda_starlight_single_scat_mode.eq.2) then
           call do_lambda_starlight_single_scattering_simple(rt_mcparams,ierror,scatsrc=.true.)
        else
           write(stdo,*) 'Lambda single scattering mode cannot be other than 0 or 1 or 2 for now.'
           stop 8762
        endif
     endif
     !
     ! Pre-compute which lines and which levels for line transfer may
     ! contribute to these wavelengths. Note that this only has to be
     ! pre-computed if the serial ray tracing is used, but we do it 
     ! nevertheless, as it will not hurt.
     !
     if(rt_incl_lines) then
        ! ------------------------------------------------------------------
        ! Attila Juhasz
        ! lines_find_active_lines_leves -> if all energy levels are known - leiden
        ! format for line data
        ! lines_find_active_lines_linelist -> for linelist mode
        ! ------------------------------------------------------------------
        !   call lines_find_active_lines_levels(camera_nrfreq,             &
        !                   camera_frequencies,inu0,inu1,lines_maxshift)
        !
        if(lines_maxnrlevels.gt.0) then
           call lines_find_active_lines_levels(camera_nrfreq,             &
                camera_frequencies,inu0,inu1,lines_maxshift)
        else
           call lines_find_active_lines_linelist(camera_nrfreq,             &
                camera_frequencies,inu0,inu1,lines_maxshift)
        endif
        ! ------------------------------------------------------------------
     endif
     !
     ! Message
     !
     if(inu0.eq.inu1) then
        write(stdo,*) 'Ray-tracing image for lambda = ', &
                1d4*cc/camera_frequencies(inu0),' micron...'
     else
        call integer_to_string(abs(inu1-inu0)+1,strint)
        write(stdo,*) 'Ray-tracing images: all '//trim(strint)//' wavelength at once...'
     endif
     !
     ! Now make the image at all wavelengths simultaneously
     !
     call camera_make_rect_image_sub(inu0,inu1)
     !
  else
     !
     ! Multi-wavelength Method 2:
     !
     ! If scattering is included, we need the scattering source function. Since this 
     ! array is easily too big to be stored for all wavelengths: In this method we
     ! compute the scattering source function for each frequency separately, and then
     ! make the corresponding image, and then go to the next frequency.
     !
     ! Tell the ray tracer that if scattering is done, then it is done
     ! one frequency at a time, i.e. the scattering source function is
     ! just one frequency bin.
     !
     camera_mcscat_monochromatic = .true.
     !
     ! Since we recompute the scattering source function for each wavelength, the domc
     ! is by default true. Note that if you make an image at a single wavelength you 
     ! may want to be able to make use of a previously computed source function, if for
     ! instance you make your next image at the same vantage point, the same wavelength
     ! but at a different zoom factor or so. In that case, please set the flag
     ! camera_scatsrc_allfreq to .true.. 
     !
     if(domc) then
        if(allocated(mc_frequencies)) deallocate(mc_frequencies)
        mc_nrfreq=1
        allocate(mc_frequencies(1:1),STAT=ierr)
     endif
     !
     ! Batched multi-wavelength 2nd-order / Doppler-catching fast path
     !
     if(camera_secondorder .and. (camera_nrfreq.gt.1) .and. (.not.camera_localobserver) .and. &
        (.not.domc) .and. (camera_tracemode.eq.1) .and. &
        ((scattering_mode.eq.0).or.camera_scatsrc_allfreq)) then
        block
           integer :: nf_blk, nst_b, i0_blk, inu_f
           integer(kind=8) :: bytes_per_nu
           logical :: cont_is_zero
           cont_is_zero = camera_catch_doppler_line .and. (.not.rt_incl_dust) .and. &
                          (.not.rt_incl_gascont) .and. (.not.rt_incl_userdef_srcalp) .and. &
                          (incl_stellarsrc.eq.0)
           if(cont_is_zero) then
              nf_blk = min(camera_nrfreq, 64)
           else
              nst_b        = merge(4, 1, camera_stokesvector)
              bytes_per_nu = int(max(1, amr_nr_vertices), 8) * int(nst_b + 1, 8) * 8_8
              nf_blk       = max(1, min(camera_nrfreq, int(64000000_8 / max(1_8, bytes_per_nu))))
           endif
           sources_localobserver = .false.
           dirx = 0.d0; diry = 0.d0; dirz = 1.d0
           ybk  = diry; zbk  = dirz
           diry = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
           dirz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
           xbk  = dirx; ybk  = diry
           dirx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
           diry =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
           if(abs(dirx**2+diry**2+dirz**2-1.d0).gt.1d-6) then
              write(stdo,*) 'ERROR in camera module: direction vector not OK.'
              write(stdo,*) dirx,diry,dirz
              stop
           endif
           ray_cart_dirx = dirx
           ray_cart_diry = diry
           ray_cart_dirz = dirz
           !
           do i0_blk=1,camera_nrfreq,nf_blk
              inu0 = i0_blk
              inu1 = min(camera_nrfreq, i0_blk + nf_blk - 1)
              if(rt_incl_lines) then
                 if(lines_maxnrlevels.gt.0) then
                    call lines_find_active_lines_levels(camera_nrfreq, &
                         camera_frequencies,inu0,inu1,lines_maxshift)
                 else
                    call lines_find_active_lines_linelist(camera_nrfreq, &
                         camera_frequencies,inu0,inu1,lines_maxshift)
                 endif
                 if(camera_catch_doppler_line) then
                    if(.not.(sources_vertex_dc_matches_active().and.allocated(sources_vertex_line_nup))) then
                       call sources_invalidate_vertex_cache()
                       if(allocated(sources_vertex_line_nup)) then
                          !$OMP PARALLEL
                          if(allocated(sources_local_line_ndown_curr)) deallocate(sources_local_line_ndown_curr)
                          if(allocated(sources_local_line_nup_curr)) deallocate(sources_local_line_nup_curr)
                          if(allocated(sources_local_line_ndown_prev)) deallocate(sources_local_line_ndown_prev)
                          if(allocated(sources_local_line_nup_prev)) deallocate(sources_local_line_nup_prev)
                          if(allocated(sources_local_line_ndown_end)) deallocate(sources_local_line_ndown_end)
                          if(allocated(sources_local_line_nup_end)) deallocate(sources_local_line_nup_end)
                          !$OMP END PARALLEL
                          deallocate(sources_cell_line_ndown)
                          deallocate(sources_cell_line_nup)
                          deallocate(sources_vertex_line_ndown)
                          deallocate(sources_vertex_line_nup)
                       endif
                       sources_vertex_lines_nractivetot = 0
                       do ispec=1,lines_nr_species
                          sources_vertex_lines_nractivetot = sources_vertex_lines_nractivetot + &
                               active_nrlines(ispec)
                       enddo
                       allocate(sources_vertex_line_nup(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                       allocate(sources_vertex_line_ndown(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                       allocate(sources_cell_line_nup(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                       allocate(sources_cell_line_ndown(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                       !$OMP PARALLEL
                       allocate(sources_local_line_nup_curr(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_ndown_curr(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_nup_prev(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_ndown_prev(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_nup_end(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_ndown_end(1:sources_vertex_lines_nractivetot))
                       !$OMP END PARALLEL
                    endif
                 endif
              endif
              if(inu1.gt.inu0) then
                 call integer_to_string(inu1-inu0+1,strint)
                 write(stdo,*) 'Ray-tracing images: '//trim(strint)//' wavelengths at once (2nd order)...'
                 call sources_compute_snualphanu_at_vertices_multi(inu0,inu1,camera_stokesvector)
                 if(sources_vertex_multi_active) then
                    call camera_make_rect_image_sub(inu0,inu1)
                 else
                    do inu_f=inu0,inu1
                       call sources_compute_snualphanu_at_vertices(inu_f,camera_stokesvector)
                       call camera_make_rect_image_sub(inu_f,inu_f)
                    enddo
                 endif
              else
                 write(stdo,*) 'Ray-tracing image for lambda = ', &
                      1d4*cc/camera_frequencies(inu0),' micron...'
                 call sources_compute_snualphanu_at_vertices(inu0,camera_stokesvector)
                 call camera_make_rect_image_sub(inu0,inu0)
              endif
           enddo
           call sources_clear_vertex_multi()
        end block
     else
     !
     ! Do a loop over all camera frequencies
     !
     do inu0=1,camera_nrfreq
        !
        ! Set this by default
        !
        inu1=inu0
        !
        ! If we must do Monte Carlo, then do this
        !
        if(domc) then
           !
           ! Set the wavelength for the Monte Carlo scattering simulation
           !
           mc_frequencies(1) = camera_frequencies(inu0)
           !
           ! Message
           !
           write(stdo,*) 'Doing scattering Monte Carlo simulation for lambda = ', &
                1d4*cc/mc_frequencies(1),' micron...'
           call flush(stdo)
           !
           ! Call the single wavelength Monte Carlo module
           !
           if(camera_lambda_starlight_single_scat_mode.eq.0) then
              call do_monte_carlo_scattering(rt_mcparams,ierror,do_resetseed,&
                                             scatsrc=.true.)
              write(stdo,*) 'Average number of scattering events per photon package = ', &
                      ieventcounttot/(1.d0*rt_mcparams%nphot_scat)
              !
              ! If the Monte Carlo settings are very conservative, then give a warning
              ! that you may want to change this (but at your own risk). 
              !
              if(mc_scat_maxtauabs.gt.5.d0) then
                 write(stdo,*) 'Tip for speed-up: By default the settings of RADMC-3D are conservative ', &
                      '(i.e. safe but slow).'
                 write(stdo,'(A68,A16,F6.2)') '   A photon package in monochromatic Monte Carlo is only destroyed ', &
                      'after tau_abs = ',mc_scat_maxtauabs
                 write(stdo,*) '   In most cases, however, an optical depth limit of 5 is enough.'
                 write(stdo,*) '   You can (though at your own risk) speed this up by adding the following ', &
                      'line to radmc3d.inp:'
                 write(stdo,*) '   mc_scat_maxtauabs = 5.d0'
              else
                 if(mc_scat_maxtauabs.gt.2.d0) then
                    write(stdo,'(A36,F6.2,A36)') ' Warning: Using mc_scat_maxtauabs = ',mc_scat_maxtauabs, &
                         ' (this is fine, but be aware of it).'
                 else
                    write(stdo,'(A36,F6.2,A34)') ' ERROR: Using mc_scat_maxtauabs = ',mc_scat_maxtauabs, &
                         ': This is too low...'
                 endif
              endif
           elseif(camera_lambda_starlight_single_scat_mode.eq.1) then
              call do_lambda_starlight_single_scattering(rt_mcparams,ierror,scatsrc=.true.)
           elseif(camera_lambda_starlight_single_scat_mode.eq.2) then
              call do_lambda_starlight_single_scattering_simple(rt_mcparams,ierror,scatsrc=.true.)
           else
              write(stdo,*) 'Lambda single scattering mode cannot be other than 0 or 1 or 2 for now.'
              stop 8762
           endif
        endif
        !
        ! Pre-compute which lines and which levels for line transfer may
        ! contribute to these wavelengths. Note that this only has to be
        ! pre-computed if the serial ray tracing is used, but we do it 
        ! nevertheless, as it will not hurt.
        !
        if(rt_incl_lines) then
           !
           ! Check which lines to include
           !
           ! ------------------------------------------------------------------
           ! Attila Juhasz
           ! lines_find_active_lines_leves -> if all energy levels are known - leiden
           ! format for line data
           ! lines_find_active_lines_linelist -> for linelist mode
           ! ------------------------------------------------------------------
           !   call lines_find_active_lines_levels(camera_nrfreq,             &
           !                   camera_frequencies,inu0,inu1,lines_maxshift)
           !
            if(lines_maxnrlevels.gt.0) then
                call lines_find_active_lines_levels(camera_nrfreq,             &
                     camera_frequencies,inu0,inu1,lines_maxshift)
            else
                call lines_find_active_lines_linelist(camera_nrfreq,             &
                     camera_frequencies,inu0,inu1,lines_maxshift)
            endif

           ! ------------------------------------------------------------------
           !
           ! If camera_catch_doppler_line.eq..true., then allocate the
           ! corner-based line quantities
           !
           if(camera_catch_doppler_line) then
              if(.not.(sources_vertex_dc_matches_active().and.allocated(sources_vertex_line_nup))) then
                 call sources_invalidate_vertex_cache()
                 if(allocated(sources_vertex_line_nup)) then
                    !$OMP PARALLEL
                    if(allocated(sources_local_line_ndown_curr)) deallocate(sources_local_line_ndown_curr)
                    if(allocated(sources_local_line_nup_curr)) deallocate(sources_local_line_nup_curr)
                    if(allocated(sources_local_line_ndown_prev)) deallocate(sources_local_line_ndown_prev)
                    if(allocated(sources_local_line_nup_prev)) deallocate(sources_local_line_nup_prev)
                    if(allocated(sources_local_line_ndown_end)) deallocate(sources_local_line_ndown_end)
                    if(allocated(sources_local_line_nup_end)) deallocate(sources_local_line_nup_end)
                    !$OMP END PARALLEL
                    deallocate(sources_cell_line_ndown)
                    deallocate(sources_cell_line_nup)
                    deallocate(sources_vertex_line_ndown)
                    deallocate(sources_vertex_line_nup)
                 endif
                 sources_vertex_lines_nractivetot = 0
                 do ispec=1,lines_nr_species
                    sources_vertex_lines_nractivetot = sources_vertex_lines_nractivetot + &
                         active_nrlines(ispec)
                 enddo
                 allocate(sources_vertex_line_nup(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                 allocate(sources_vertex_line_ndown(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                 allocate(sources_cell_line_nup(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                 allocate(sources_cell_line_ndown(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                 !$OMP PARALLEL
                 allocate(sources_local_line_nup_curr(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_ndown_curr(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_nup_prev(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_ndown_prev(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_nup_end(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_ndown_end(1:sources_vertex_lines_nractivetot))
                 !$OMP END PARALLEL
              endif
           endif
        endif
        !
        ! Message
        !
        write(stdo,*) 'Ray-tracing image for lambda = ', &
                1d4*cc/camera_frequencies(inu0),' micron...'
        !
        ! If we do second order integration of the transfer equation,
        ! we must compute the emissivities at the corner points of the
        ! cells (the vertex grid). 
        !
        if(camera_secondorder) then
           !
           ! Set some flags and values
           !
           sources_localobserver = camera_localobserver
           !
           ! Do some preparations 
           !
           if(.not.camera_localobserver) then
              !
              ! Set the direction vector, if observer is at infinity
              ! 
              ! Note: this is necessary only for the inclusion of the scattering
              !       source function from the Monte Carlo module. This is
              !       anyway unavailable for local observer mode. 
              !
              dirx = 0.d0
              diry = 0.d0
              dirz = 1.d0
              ybk  = diry
              zbk  = dirz
              diry = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
              dirz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
              xbk  = dirx
              ybk  = diry
              dirx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
              diry =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
              if(abs(dirx**2+diry**2+dirz**2-1.d0).gt.1d-6) then
                 write(stdo,*) 'ERROR in camera module: direction vector not OK.'
                 write(stdo,*) dirx,diry,dirz
                 stop
              endif
              ray_cart_dirx = dirx
              ray_cart_diry = diry
              ray_cart_dirz = dirz
           else
              !
              ! Local observer mode, so set the observer position
              !
              sources_observer_position(:) = camera_observer_position(:)
           endif
           !
           ! Then call the subroutine
           !
           call sources_compute_snualphanu_at_vertices(inu0,camera_stokesvector)
        endif
        !
        ! Now make the image for this wavelength only
        !
        call camera_make_rect_image_sub(inu0,inu1)
        !
     enddo
     endif
     !
  endif
  !
  ! Check if refinement was sufficient
  !
  if(camera_warn_resolution) then
     write(stdo,*) 'WARNING: The currently produced image is not '
     write(stdo,*) '         guaranteed to have the correct flux '
     write(stdo,*) '         because it does not use the flux'
     write(stdo,*) '         conserving recursive pixeling.'
     write(stdo,*) '    Tip: Use fluxcons argument in command line.'
  endif
  !
  ! Close (if necessary) the "subpixeling_diagnostics.out" file
  ! and switch this diagnostics off, so that it won't do this each
  ! image in case you render a spectrum or SED.
  !
  if(camera_diagnostics_subpix) then
     close(10)
     camera_diagnostics_subpix = .false.
  endif
  !
  ! If the tausurface mode is on, then deallocate some arrays
  !
  if(dotausurf) then
     !$OMP PARALLEL
     if(allocated(camera_dstop)) deallocate(camera_dstop)
     if(allocated(camera_zstop)) deallocate(camera_zstop)
     if(allocated(camera_ystop)) deallocate(camera_ystop)
     if(allocated(camera_xstop)) deallocate(camera_xstop)
     if(allocated(camera_taustop)) deallocate(camera_taustop)
     !$OMP END PARALLEL
  endif
  cam_ray_precomp_valid = .false.
  call sources_clear_cell_cache()
  call sources_clear_vertex_multi()
  !
  !--------------------------------------------------------------
  !        A sub-subroutine for making the image
  !--------------------------------------------------------------
  !
  contains
  subroutine camera_make_rect_image_sub(inu00,inu11)
    implicit none
    integer :: inu00,inu11
    integer :: inuu,ix_l,iy_l,npixtot_l,npixfine_l,npixtot_t,npixfine_t
    integer :: backup_nrrefine,backup_tracemode
    integer :: nf_tot,nf_tile,it0,it1,nf_t,nst_l
    integer :: max_bfs_lev,ilev,n_reached,n_split,n_cur,n_p,ip,ic,c0,pidx,nrrem,chunk_bfs
    integer :: cam4_mode,nx2,ny2,nx_even,ny_even,ix_b,iy_b,k4,abort_lvl,p2_mask,kx4(4),ky4(4)
    logical :: warn_tausurf_problem,flag_quv_too_big,need_pass2,use_bfs,warn_res_l
    double precision :: px_l,py_l,quvsq_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l,dist_l,cdx_l
    double precision :: dx_prev,dy_prev,dx_cur,dy_cur,sub_thresh,max_dx_cur,px_p,py_p
    double precision :: dx_base_l,init_v
    double precision :: px4(4),py4(4),tstop4(4),val4_st(4,4),cdx4(4),xs4(4),ys4(4),zs4(4),ds4(4)
    double precision, allocatable :: intens_loc(:,:),extlum_t(:)
    logical, allocatable :: split0(:,:)
    type(cam_ref_level_t), allocatable :: bfs_lev(:)
    !
    ! Reset some non-essential counters
    !
    camera_subpixeling_npixfine = 0
    camera_subpixeling_npixtot  = 0
    npixtot_l  = 0
    npixfine_l = 0
    nf_tot     = inu11 - inu00 + 1
    nst_l      = merge(4, 1, camera_stokesvector)
    nx2        = camera_image_nx / 2
    ny2        = camera_image_ny / 2
    nx_even    = 2 * nx2
    ny_even    = 2 * ny2
    !
    ! Here we decide whether to make a "normal" image or
    ! whether we find the tau=1 surface 
    !
    if(.not.dotausurf) then
       nf_tile = sources_cell_cache_max_nf(camera_stokesvector,camera_tracemode)
       if((nf_tile.le.0).or.(nf_tile.ge.nf_tot)) nf_tile = nf_tot
       use_bfs = (.not.star_sphere).and.(.not.camera_diagnostics_subpix).and.(camera_nrrefine.gt.0)
       if(use_bfs) then
          if(abs(pdx-pdy).gt.1.d-6*(pdx+pdy)) then
             write(stdo,*) 'ERROR in camera module: Non-square pixels not allowed.'
             write(stdo,*) '  pdx = ',pdx,', pdy = ' ,pdy
             stop
          endif
          allocate(split0(1:camera_image_nx,1:camera_image_ny))
          max_bfs_lev = min(camera_nrrefine, 64)
          allocate(bfs_lev(1:max_bfs_lev))
       endif
       flag_quv_too_big = .false.
       warn_res_l       = .false.
       !
       do it0=inu00,inu11,nf_tile
          it1  = min(inu11, it0 + nf_tile - 1)
          nf_t = it1 - it0 + 1
          npixtot_t  = 0
          npixfine_t = 0
          !
          ! Build 1st-order cell cache for this wavelength tile if eligible
          !
          call sources_build_cell_cache(it0,it1,camera_stokesvector,camera_tracemode)
          !
          ! Check 4-ray AVX2 single-wavelength cached / 2nd-order pixel-packet eligibility
          !
          cam4_mode = 0
          if((nf_t.eq.1) .and. (camera_tracemode.eq.1) .and. (radmc_has_avx2_walkers().ne.0) .and. &
             (.not.star_sphere) .and. (.not.camera_diagnostics_subpix) .and.                      &
             (.not.allocated(amrray_spheres_r)) .and. (.not.allocated(amrray_spheres_sphidx)) .and. &
             (.not.amrray_selfcheck) .and. (igrid_type.lt.100) .and. (incl_thermbc.eq.0) .and.    &
             (alignment_mode.eq.0) .and. (debug_check_all.eq.0)) then
             if((.not.camera_secondorder) .and. sources_cache_active .and. &
                (sources_cache_inu0.eq.it0) .and. (sources_cache_inu1.eq.it1) .and. &
                (sources_cache_nst.eq.nst_l)) then
                if((igrid_coord.ge.100).and.(igrid_coord.lt.200).and.(.not.amr_tree_present).and. &
                   (amr_ydim.ne.0).and.(amr_zdim.eq.0).and.allocated(amrray_finegrid_rsq).and.    &
                   allocated(amrray_finegrid_th).and.allocated(cam_sph_topq).and.                 &
                   allocated(cam_sph_rc).and.(.not.((camera_maxdphi.gt.0.d0).and.dust_2daniso))) then
                   cam4_mode = 1
                elseif((igrid_coord.ge.100).and.(igrid_coord.lt.200).and.(.not.amr_tree_present).and. &
                   (amr_ydim.ne.0).and.(amr_zdim.ne.0).and.allocated(amrray_finegrid_rsq).and.        &
                   allocated(amrray_finegrid_th).and.allocated(amrray_finegrid_ph).and.               &
                   allocated(cam_sph_topq).and.allocated(cam_sph_rc).and.                             &
                   (.not.((camera_maxdphi.gt.0.d0).and.dust_2daniso))) then
                   cam4_mode = 4
                elseif((igrid_coord.lt.100).and.(.not.amr_tree_present)) then
                   cam4_mode = 2
                elseif((igrid_coord.lt.100).and.amr_tree_present.and.amrray_leaf_flat_ready) then
                   cam4_mode = 3
                endif
             elseif(camera_secondorder .and. (.not.camera_stokesvector) .and. &
                    (.not.camera_catch_doppler_line) .and.                    &
                    (.not.(sources_vertex_multi_active .and. (sources_vertex_multi_inu0.eq.it0) .and. &
                           (sources_vertex_multi_inu1.eq.it1))) .and.         &
                    allocated(sources_vertex_anu) .and. allocated(sources_vertex_snu)) then
                if((igrid_coord.ge.100).and.(igrid_coord.lt.200).and.(.not.amr_tree_present).and. &
                   (amr_xdim.eq.1).and.(amr_ydim.eq.1).and.(amr_zdim.eq.0).and.                   &
                   allocated(amrray_finegrid_rsq).and.allocated(amrray_finegrid_th).and.          &
                   allocated(cam_sph_topq).and.allocated(cam_sph_rc)) then
                   cam4_mode = 11
                elseif((igrid_coord.lt.100).and.amr_tree_present.and.amrray_leaf_flat_ready.and.  &
                   (amr_xdim.eq.1).and.(amr_ydim.eq.1).and.(amr_zdim.eq.1).and.                   &
                   allocated(amr_cell_corners)) then
                   cam4_mode = 13
                endif
             endif
          endif
          !
          if(use_bfs) then
             if(incl_extlum.ne.0) then
                allocate(extlum_t(1:nf_t))
                do inuu=1,nf_t
                   extlum_t(inuu) = find_extlumintens_interpol(camera_frequencies(it0+inuu-1))
                enddo
                init_v = extlum_t(1)
             else
                init_v = 0.d0
             endif
             !
             ! Breadth-first Level 0: trace all coarse pixels in parallel
             !
             sub_thresh = max(pdx,pdy)
             n_split    = 0
             if(cam4_mode.gt.0) then
                if((cam4_mode.eq.3).or.(cam4_mode.eq.13)) then
                   dx_base_l = amr_grid_xi(2,1) - amr_grid_xi(1,1)
                   abort_lvl = 0
                   do while((abort_lvl.lt.30).and. &
                            (sub_thresh.le.(dx_base_l / dble(ishft(1,abort_lvl)))*camera_refine_criterion))
                      abort_lvl = abort_lvl + 1
                   enddo
                else
                   abort_lvl = -1
                endif
                !$OMP PARALLEL DEFAULT(SHARED) &
                !$OMP& PRIVATE(iy_b,ix_b,ix_l,iy_l,k4,px4,py4,tstop4,val4_st,cdx4,xs4,ys4,zs4,ds4,kx4,ky4) &
                !$OMP& REDUCTION(+:npixtot_t,npixfine_t,n_split)
                tstop4(1:4) = 1.d91
                !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC, 8)
                do iy_b=1,ny2
                   do ix_b=1,nx2
                      ix_l = 2*ix_b - 1
                      iy_l = 2*iy_b - 1
                      kx4(1) = ix_l;   ky4(1) = iy_l
                      kx4(2) = ix_l+1; ky4(2) = iy_l
                      kx4(3) = ix_l;   ky4(3) = iy_l+1
                      kx4(4) = ix_l+1; ky4(4) = iy_l+1
                      px4(1) = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                      px4(2) = camera_zoomcenter_x + ((ix_l  )-(0.5d0*(camera_image_nx-1)))*pdx
                      px4(3) = px4(1)
                      px4(4) = px4(2)
                      py4(1) = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                      py4(2) = py4(1)
                      py4(3) = camera_zoomcenter_y + ((iy_l  )-(0.5d0*(camera_image_ny-1)))*pdy
                      py4(4) = py4(3)
                      call camera_trace4_quad_cached(cam4_mode, nst_l, px4, py4, 0, .true., sub_thresh, &
                                                     abort_lvl, init_v, 15, tstop4,                     &
                                                     val4_st, cdx4, xs4, ys4, zs4, ds4)
                      npixtot_t = npixtot_t + 4
                      do k4=1,4
                         if(sub_thresh.gt.cdx4(k4)*camera_refine_criterion) then
                            split0(kx4(k4),ky4(k4)) = .true.
                            n_split = n_split + 1
                         else
                            split0(kx4(k4),ky4(k4)) = .false.
                            npixfine_t = npixfine_t + 1
                            camera_rect_image_iquv(kx4(k4),ky4(k4),it0,1:nst_l) = val4_st(1:nst_l,k4)
                         endif
                      enddo
                   enddo
                enddo
                !$OMP END DO
                !$OMP END PARALLEL
                !
                ! Odd border pixels (if nx or ny is odd)
                !
                if((nx_even.lt.camera_image_nx).or.(ny_even.lt.camera_image_ny)) then
                   allocate(intens_loc(1:camera_nrfreq,1:4))
                   if(nx_even.lt.camera_image_nx) then
                      ix_l = camera_image_nx
                      px_l = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                      do iy_l=1,ny_even
                         py_l = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                         call camera_set_ray(px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l,dist_l)
                         intens_loc(it0,1) = init_v
                         if(nst_l.eq.4) intens_loc(it0,2:4) = 0.d0
                         call camera_serial_raytrace(camera_nrfreq,it0,it1,x_l,y_l,z_l, &
                                                     dirx_l,diry_l,dirz_l,dist_l,cdx_l, &
                                                     intens_loc,need_celldxmin=.true.,  &
                                                     subpix_thresh=sub_thresh)
                         npixtot_t = npixtot_t + 1
                         if(sub_thresh.gt.cdx_l*camera_refine_criterion) then
                            split0(ix_l,iy_l) = .true.
                            n_split = n_split + 1
                         else
                            split0(ix_l,iy_l) = .false.
                            npixfine_t = npixfine_t + 1
                            camera_rect_image_iquv(ix_l,iy_l,it0,1:nst_l) = intens_loc(it0,1:nst_l)
                         endif
                      enddo
                   endif
                   if(ny_even.lt.camera_image_ny) then
                      iy_l = camera_image_ny
                      py_l = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                      do ix_l=1,camera_image_nx
                         px_l = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                         call camera_set_ray(px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l,dist_l)
                         intens_loc(it0,1) = init_v
                         if(nst_l.eq.4) intens_loc(it0,2:4) = 0.d0
                         call camera_serial_raytrace(camera_nrfreq,it0,it1,x_l,y_l,z_l, &
                                                     dirx_l,diry_l,dirz_l,dist_l,cdx_l, &
                                                     intens_loc,need_celldxmin=.true.,  &
                                                     subpix_thresh=sub_thresh)
                         npixtot_t = npixtot_t + 1
                         if(sub_thresh.gt.cdx_l*camera_refine_criterion) then
                            split0(ix_l,iy_l) = .true.
                            n_split = n_split + 1
                         else
                            split0(ix_l,iy_l) = .false.
                            npixfine_t = npixfine_t + 1
                            camera_rect_image_iquv(ix_l,iy_l,it0,1:nst_l) = intens_loc(it0,1:nst_l)
                         endif
                      enddo
                   endif
                   deallocate(intens_loc)
                endif
             else
                !$OMP PARALLEL DEFAULT(SHARED) &
                !$OMP& PRIVATE(iy_l,ix_l,px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l,dist_l,cdx_l,intens_loc) &
                !$OMP& REDUCTION(+:npixtot_t,npixfine_t,n_split)
                allocate(intens_loc(1:camera_nrfreq,1:4))
                !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC, 16)
                do iy_l=1,camera_image_ny
                   do ix_l=1,camera_image_nx
                      px_l = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                      py_l = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                      call camera_set_ray(px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l,dist_l)
                      if(incl_extlum.eq.0) then
                         intens_loc(it0:it1,1:nst_l) = 0.d0
                      else
                         intens_loc(it0:it1,1) = extlum_t(1:nf_t)
                         if(nst_l.eq.4) intens_loc(it0:it1,2:4) = 0.d0
                      endif
                      call camera_serial_raytrace(camera_nrfreq,it0,it1,x_l,y_l,z_l, &
                                                  dirx_l,diry_l,dirz_l,dist_l,cdx_l, &
                                                  intens_loc,need_celldxmin=.true.,  &
                                                  subpix_thresh=sub_thresh)
                      npixtot_t = npixtot_t + 1
                      if(sub_thresh.gt.cdx_l*camera_refine_criterion) then
                         split0(ix_l,iy_l) = .true.
                         n_split = n_split + 1
                      else
                         split0(ix_l,iy_l) = .false.
                         npixfine_t = npixfine_t + 1
                         camera_rect_image_iquv(ix_l,iy_l,it0:it1,1:nst_l) = intens_loc(it0:it1,1:nst_l)
                      endif
                   enddo
                enddo
                !$OMP END DO
                deallocate(intens_loc)
                !$OMP END PARALLEL
             endif
             !
             ! Parallel breadth-first refinement levels 1..max_bfs_lev
             !
             if(n_split.gt.0) then
                dx_prev = pdx
                dy_prev = pdy
                n_cur   = 4 * n_split
                bfs_lev(1)%n = n_cur
                allocate(bfs_lev(1)%parent(1:n_split))
                allocate(bfs_lev(1)%px(1:n_cur), bfs_lev(1)%py(1:n_cur))
                allocate(bfs_lev(1)%val(1:nf_t,1:nst_l,1:n_cur))
                allocate(bfs_lev(1)%split(1:n_cur))
                ip = 0
                do iy_l=1,camera_image_ny
                   py_p = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                   do ix_l=1,camera_image_nx
                      if(split0(ix_l,iy_l)) then
                         ip = ip + 1
                         bfs_lev(1)%parent(ip) = (iy_l - 1) * camera_image_nx + ix_l
                         px_p = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                         c0   = 4 * (ip - 1)
                         bfs_lev(1)%px(c0+1) = px_p - 0.25d0*dx_prev; bfs_lev(1)%py(c0+1) = py_p - 0.25d0*dy_prev
                         bfs_lev(1)%px(c0+2) = px_p + 0.25d0*dx_prev; bfs_lev(1)%py(c0+2) = py_p - 0.25d0*dy_prev
                         bfs_lev(1)%px(c0+3) = px_p - 0.25d0*dx_prev; bfs_lev(1)%py(c0+3) = py_p + 0.25d0*dy_prev
                         bfs_lev(1)%px(c0+4) = px_p + 0.25d0*dx_prev; bfs_lev(1)%py(c0+4) = py_p + 0.25d0*dy_prev
                      endif
                   enddo
                enddo
                !
                n_reached = 0
                do ilev=1,max_bfs_lev
                   dx_cur     = 0.5d0 * dx_prev
                   dy_cur     = 0.5d0 * dy_prev
                   max_dx_cur = max(dx_cur, dy_cur)
                   nrrem      = camera_nrrefine - ilev
                   n_cur      = bfs_lev(ilev)%n
                   n_split    = 0
                   chunk_bfs  = max(1, min(8, n_cur / 64))
                   if((ilev.eq.max_bfs_lev).and.(nrrem.gt.0)) then
                      !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(ic,intens_loc) &
                      !$OMP& REDUCTION(+:npixtot_t,npixfine_t)
                      allocate(intens_loc(1:camera_nrfreq,1:4))
                      !$OMP DO SCHEDULE(DYNAMIC, 1)
                      do ic=1,n_cur
                         call camera_compute_one_pixel(camera_nrfreq,it0,it1, &
                              bfs_lev(ilev)%px(ic),bfs_lev(ilev)%py(ic),dx_cur,dy_cur, &
                              nrrem,intens_loc,-1,npixtot_t,npixfine_t)
                         bfs_lev(ilev)%val(1:nf_t,1:nst_l,ic) = intens_loc(it0:it1,1:nst_l)
                         bfs_lev(ilev)%split(ic) = .false.
                      enddo
                      !$OMP END DO
                      deallocate(intens_loc)
                      !$OMP END PARALLEL
                   elseif(cam4_mode.gt.0) then
                      if(nrrem.gt.0) then
                         sub_thresh = max_dx_cur
                      else
                         sub_thresh = -1.d0
                      endif
                      if(((cam4_mode.eq.3).or.(cam4_mode.eq.13)).and.(sub_thresh.gt.0.d0)) then
                         dx_base_l = amr_grid_xi(2,1) - amr_grid_xi(1,1)
                         abort_lvl = 0
                         do while((abort_lvl.lt.30).and. &
                                  (sub_thresh.le.(dx_base_l / dble(ishft(1,abort_lvl)))*camera_refine_criterion))
                            abort_lvl = abort_lvl + 1
                         enddo
                      else
                         abort_lvl = -1
                      endif
                      n_p = n_cur / 4
                      chunk_bfs = max(1, min(4, n_p / 32))
                      !$OMP PARALLEL DEFAULT(SHARED) &
                      !$OMP& PRIVATE(ip,c0,k4,ic,px4,py4,tstop4,val4_st,cdx4,xs4,ys4,zs4,ds4) &
                      !$OMP& REDUCTION(+:npixtot_t,npixfine_t,n_split) REDUCTION(.or.:warn_res_l)
                      tstop4(1:4) = 1.d91
                      !$OMP DO SCHEDULE(DYNAMIC, chunk_bfs)
                      do ip=1,n_p
                         c0 = 4 * (ip - 1)
                         px4(1:4) = bfs_lev(ilev)%px(c0+1:c0+4)
                         py4(1:4) = bfs_lev(ilev)%py(c0+1:c0+4)
                         call camera_trace4_quad_cached(cam4_mode, nst_l, px4, py4, 0, .true., sub_thresh, &
                                                        abort_lvl, init_v, 15, tstop4,                     &
                                                        val4_st, cdx4, xs4, ys4, zs4, ds4)
                         npixtot_t = npixtot_t + 4
                         do k4=1,4
                            ic = c0 + k4
                            if(max_dx_cur.gt.cdx4(k4)*camera_refine_criterion) then
                               if(nrrem.gt.0) then
                                  bfs_lev(ilev)%split(ic) = .true.
                                  n_split = n_split + 1
                               else
                                  bfs_lev(ilev)%split(ic) = .false.
                                  warn_res_l = .true.
                                  bfs_lev(ilev)%val(1,1:nst_l,ic) = val4_st(1:nst_l,k4)
                               endif
                            else
                               bfs_lev(ilev)%split(ic) = .false.
                               npixfine_t = npixfine_t + 1
                               bfs_lev(ilev)%val(1,1:nst_l,ic) = val4_st(1:nst_l,k4)
                            endif
                         enddo
                      enddo
                      !$OMP END DO
                      !$OMP END PARALLEL
                   else
                      if(nrrem.gt.0) then
                         sub_thresh = max_dx_cur
                      else
                         sub_thresh = -1.d0
                      endif
                      !$OMP PARALLEL DEFAULT(SHARED) &
                      !$OMP& PRIVATE(ic,px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l,dist_l,cdx_l,intens_loc) &
                      !$OMP& REDUCTION(+:npixtot_t,npixfine_t,n_split) REDUCTION(.or.:warn_res_l)
                      allocate(intens_loc(1:camera_nrfreq,1:4))
                      !$OMP DO SCHEDULE(DYNAMIC, chunk_bfs)
                      do ic=1,n_cur
                         px_l = bfs_lev(ilev)%px(ic)
                         py_l = bfs_lev(ilev)%py(ic)
                         call camera_set_ray(px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l,dist_l)
                         if(incl_extlum.eq.0) then
                            intens_loc(it0:it1,1:nst_l) = 0.d0
                         else
                            intens_loc(it0:it1,1) = extlum_t(1:nf_t)
                            if(nst_l.eq.4) intens_loc(it0:it1,2:4) = 0.d0
                         endif
                         call camera_serial_raytrace(camera_nrfreq,it0,it1,x_l,y_l,z_l, &
                                                     dirx_l,diry_l,dirz_l,dist_l,cdx_l, &
                                                     intens_loc,need_celldxmin=.true.,  &
                                                     subpix_thresh=sub_thresh)
                         npixtot_t = npixtot_t + 1
                         if(max_dx_cur.gt.cdx_l*camera_refine_criterion) then
                            if(nrrem.gt.0) then
                               bfs_lev(ilev)%split(ic) = .true.
                               n_split = n_split + 1
                            else
                               bfs_lev(ilev)%split(ic) = .false.
                               warn_res_l = .true.
                               bfs_lev(ilev)%val(1:nf_t,1:nst_l,ic) = intens_loc(it0:it1,1:nst_l)
                            endif
                         else
                            bfs_lev(ilev)%split(ic) = .false.
                            npixfine_t = npixfine_t + 1
                            bfs_lev(ilev)%val(1:nf_t,1:nst_l,ic) = intens_loc(it0:it1,1:nst_l)
                         endif
                      enddo
                      !$OMP END DO
                      deallocate(intens_loc)
                      !$OMP END PARALLEL
                   endif
                   n_reached = ilev
                   if((n_split.eq.0).or.(ilev.eq.max_bfs_lev)) exit
                   !
                   ! Compact next refinement level in deterministic parent order
                   !
                   bfs_lev(ilev+1)%n = 4 * n_split
                   allocate(bfs_lev(ilev+1)%parent(1:n_split))
                   allocate(bfs_lev(ilev+1)%px(1:4*n_split), bfs_lev(ilev+1)%py(1:4*n_split))
                   allocate(bfs_lev(ilev+1)%val(1:nf_t,1:nst_l,1:4*n_split))
                   allocate(bfs_lev(ilev+1)%split(1:4*n_split))
                   ip = 0
                   do ic=1,n_cur
                      if(bfs_lev(ilev)%split(ic)) then
                         ip = ip + 1
                         bfs_lev(ilev+1)%parent(ip) = ic
                         px_p = bfs_lev(ilev)%px(ic)
                         py_p = bfs_lev(ilev)%py(ic)
                         c0   = 4 * (ip - 1)
                         bfs_lev(ilev+1)%px(c0+1) = px_p - 0.25d0*dx_cur; bfs_lev(ilev+1)%py(c0+1) = py_p - 0.25d0*dy_cur
                         bfs_lev(ilev+1)%px(c0+2) = px_p + 0.25d0*dx_cur; bfs_lev(ilev+1)%py(c0+2) = py_p - 0.25d0*dy_cur
                         bfs_lev(ilev+1)%px(c0+3) = px_p - 0.25d0*dx_cur; bfs_lev(ilev+1)%py(c0+3) = py_p + 0.25d0*dy_cur
                         bfs_lev(ilev+1)%px(c0+4) = px_p + 0.25d0*dx_cur; bfs_lev(ilev+1)%py(c0+4) = py_p + 0.25d0*dy_cur
                      endif
                   enddo
                   dx_prev = dx_cur
                   dy_prev = dy_cur
                enddo
                !
                ! Deterministic bottom-up fold matching recursive (((c1+c2)+c3)+c4)*0.25 order
                !
                do ilev=n_reached,2,-1
                   n_p = size(bfs_lev(ilev)%parent)
                   !$OMP PARALLEL DO IF(n_p.ge.256) DEFAULT(SHARED) PRIVATE(ip,pidx,c0) SCHEDULE(STATIC)
                   do ip=1,n_p
                      pidx = bfs_lev(ilev)%parent(ip)
                      c0   = 4 * (ip - 1)
                      bfs_lev(ilev-1)%val(1:nf_t,1:nst_l,pidx) = &
                           (((bfs_lev(ilev)%val(1:nf_t,1:nst_l,c0+1) + bfs_lev(ilev)%val(1:nf_t,1:nst_l,c0+2)) + &
                             bfs_lev(ilev)%val(1:nf_t,1:nst_l,c0+3)) + bfs_lev(ilev)%val(1:nf_t,1:nst_l,c0+4)) * 0.25d0
                   enddo
                   !$OMP END PARALLEL DO
                   deallocate(bfs_lev(ilev)%parent,bfs_lev(ilev)%px,bfs_lev(ilev)%py, &
                              bfs_lev(ilev)%val,bfs_lev(ilev)%split)
                   bfs_lev(ilev)%n = 0
                enddo
                n_p = size(bfs_lev(1)%parent)
                !$OMP PARALLEL DO IF(n_p.ge.256) DEFAULT(SHARED) PRIVATE(ip,pidx,iy_l,ix_l,c0) SCHEDULE(STATIC)
                do ip=1,n_p
                   pidx = bfs_lev(1)%parent(ip)
                   iy_l = (pidx - 1) / camera_image_nx + 1
                   ix_l = pidx - (iy_l - 1) * camera_image_nx
                   c0   = 4 * (ip - 1)
                   camera_rect_image_iquv(ix_l,iy_l,it0:it1,1:nst_l) = &
                        (((bfs_lev(1)%val(1:nf_t,1:nst_l,c0+1) + bfs_lev(1)%val(1:nf_t,1:nst_l,c0+2)) + &
                          bfs_lev(1)%val(1:nf_t,1:nst_l,c0+3)) + bfs_lev(1)%val(1:nf_t,1:nst_l,c0+4)) * 0.25d0
                enddo
                !$OMP END PARALLEL DO
                deallocate(bfs_lev(1)%parent,bfs_lev(1)%px,bfs_lev(1)%py, &
                           bfs_lev(1)%val,bfs_lev(1)%split)
                bfs_lev(1)%n = 0
             endif
             if(allocated(extlum_t)) deallocate(extlum_t)
             !
             if(camera_stokesvector) then
                !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED) PRIVATE(iy_l,ix_l,inuu,quvsq_l) &
                !$OMP& REDUCTION(.or.:flag_quv_too_big) SCHEDULE(STATIC)
                do iy_l=1,camera_image_ny
                   do ix_l=1,camera_image_nx
                      do inuu=it0,it1
                         quvsq_l = camera_rect_image_iquv(ix_l,iy_l,inuu,2)**2 + &
                                   camera_rect_image_iquv(ix_l,iy_l,inuu,3)**2 + &
                                   camera_rect_image_iquv(ix_l,iy_l,inuu,4)**2
                         if(quvsq_l.gt.0.d0) then
                            if(camera_rect_image_iquv(ix_l,iy_l,inuu,1).eq.0.d0) then
                               write(stdo,*) 'INTERNAL ERROR: Q^2+U^2+V^2>0 but I=0...'
                               write(stdo,*) '    Warn author.'
                               stop
                            endif
                            quvsq_l = quvsq_l / camera_rect_image_iquv(ix_l,iy_l,inuu,1)**2
                            if(quvsq_l.gt.1.000001d0) flag_quv_too_big = .true.
                         endif
                      enddo
                   enddo
                enddo
                !$OMP END PARALLEL DO
             endif
          elseif((cam4_mode.gt.0).and.(camera_nrrefine.le.0)) then
             !
             ! 4-ray AVX2 single-wavelength cached image without sub-pixeling (e.g., nofluxcons / localobserver)
             !
             if(abs(pdx-pdy).gt.1.d-6*(pdx+pdy)) then
                write(stdo,*) 'ERROR in camera module: Non-square pixels not allowed.'
                write(stdo,*) '  pdx = ',pdx,', pdy = ' ,pdy
                stop
             endif
             if(incl_extlum.ne.0) then
                init_v = find_extlumintens_interpol(camera_frequencies(it0))
             else
                init_v = 0.d0
             endif
             !$OMP PARALLEL DEFAULT(SHARED) &
             !$OMP& PRIVATE(iy_b,ix_b,ix_l,iy_l,k4,px4,py4,tstop4,val4_st,cdx4,xs4,ys4,zs4,ds4,kx4,ky4) &
             !$OMP& REDUCTION(+:npixtot_t,npixfine_t)
             tstop4(1:4) = 1.d91
             !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC, 8)
             do iy_b=1,ny2
                do ix_b=1,nx2
                   ix_l = 2*ix_b - 1
                   iy_l = 2*iy_b - 1
                   kx4(1) = ix_l;   ky4(1) = iy_l
                   kx4(2) = ix_l+1; ky4(2) = iy_l
                   kx4(3) = ix_l;   ky4(3) = iy_l+1
                   kx4(4) = ix_l+1; ky4(4) = iy_l+1
                   px4(1) = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                   px4(2) = camera_zoomcenter_x + ((ix_l  )-(0.5d0*(camera_image_nx-1)))*pdx
                   px4(3) = px4(1)
                   px4(4) = px4(2)
                   py4(1) = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                   py4(2) = py4(1)
                   py4(3) = camera_zoomcenter_y + ((iy_l  )-(0.5d0*(camera_image_ny-1)))*pdy
                   py4(4) = py4(3)
                   call camera_trace4_quad_cached(cam4_mode, nst_l, px4, py4, 0, .false., -1.d0, &
                                                  -1, init_v, 15, tstop4,                        &
                                                  val4_st, cdx4, xs4, ys4, zs4, ds4)
                   npixtot_t  = npixtot_t  + 4
                   npixfine_t = npixfine_t + 4
                   do k4=1,4
                      camera_rect_image_iquv(kx4(k4),ky4(k4),it0,1:nst_l) = val4_st(1:nst_l,k4)
                   enddo
                enddo
             enddo
             !$OMP END DO
             !$OMP END PARALLEL
             if((nx_even.lt.camera_image_nx).or.(ny_even.lt.camera_image_ny)) then
                allocate(intens_loc(1:camera_nrfreq,1:4))
                if(nx_even.lt.camera_image_nx) then
                   ix_l = camera_image_nx
                   px_l = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                   do iy_l=1,ny_even
                      py_l = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                      call camera_compute_one_pixel(camera_nrfreq,it0,it1,px_l,py_l,pdx,pdy, &
                                                    camera_nrrefine,intens_loc,-1,           &
                                                    npixtot_t,npixfine_t)
                      camera_rect_image_iquv(ix_l,iy_l,it0,1:nst_l) = intens_loc(it0,1:nst_l)
                   enddo
                endif
                if(ny_even.lt.camera_image_ny) then
                   iy_l = camera_image_ny
                   py_l = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                   do ix_l=1,camera_image_nx
                      px_l = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                      call camera_compute_one_pixel(camera_nrfreq,it0,it1,px_l,py_l,pdx,pdy, &
                                                    camera_nrrefine,intens_loc,-1,           &
                                                    npixtot_t,npixfine_t)
                      camera_rect_image_iquv(ix_l,iy_l,it0,1:nst_l) = intens_loc(it0,1:nst_l)
                   enddo
                endif
                deallocate(intens_loc)
             endif
             if(camera_stokesvector) then
                !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED) PRIVATE(iy_l,ix_l,quvsq_l) &
                !$OMP& REDUCTION(.or.:flag_quv_too_big) SCHEDULE(STATIC)
                do iy_l=1,camera_image_ny
                   do ix_l=1,camera_image_nx
                      quvsq_l = camera_rect_image_iquv(ix_l,iy_l,it0,2)**2 + &
                                camera_rect_image_iquv(ix_l,iy_l,it0,3)**2 + &
                                camera_rect_image_iquv(ix_l,iy_l,it0,4)**2
                      if(quvsq_l.gt.0.d0) then
                         if(camera_rect_image_iquv(ix_l,iy_l,it0,1).eq.0.d0) then
                            write(stdo,*) 'INTERNAL ERROR: Q^2+U^2+V^2>0 but I=0...'
                            write(stdo,*) '    Warn author.'
                            stop
                         endif
                         quvsq_l = quvsq_l / camera_rect_image_iquv(ix_l,iy_l,it0,1)**2
                         if(quvsq_l.gt.1.000001d0) flag_quv_too_big = .true.
                      endif
                   enddo
                enddo
                !$OMP END PARALLEL DO
             endif
          else
             !
             ! Make a "normal" image in parallel across pixels
             !
             !$OMP PARALLEL IF(.not.camera_diagnostics_subpix) DEFAULT(SHARED) &
             !$OMP& PRIVATE(iy_l,ix_l,px_l,py_l,inuu,quvsq_l,intens_loc) &
             !$OMP& REDUCTION(.or.:flag_quv_too_big) REDUCTION(+:npixtot_t,npixfine_t)
             allocate(intens_loc(1:camera_nrfreq,1:4))
             !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC, 1)
             do iy_l=1,camera_image_ny
                do ix_l=1,camera_image_nx
                   px_l = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                   py_l = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                   call camera_compute_one_pixel(camera_nrfreq,it0,it1,px_l,py_l,pdx,pdy, &
                                                 camera_nrrefine,intens_loc,-1,           &
                                                 npixtot_t,npixfine_t)
                   camera_rect_image_iquv(ix_l,iy_l,it0:it1,1) = intens_loc(it0:it1,1)
                   if(camera_stokesvector) then
                      camera_rect_image_iquv(ix_l,iy_l,it0:it1,2) = intens_loc(it0:it1,2)
                      camera_rect_image_iquv(ix_l,iy_l,it0:it1,3) = intens_loc(it0:it1,3)
                      camera_rect_image_iquv(ix_l,iy_l,it0:it1,4) = intens_loc(it0:it1,4)
                      do inuu=it0,it1
                         quvsq_l = intens_loc(inuu,2)**2 + &
                                   intens_loc(inuu,3)**2 + &
                                   intens_loc(inuu,4)**2
                         if(quvsq_l.gt.0.d0) then
                            if(intens_loc(inuu,1).eq.0.d0) then
                               write(stdo,*) 'INTERNAL ERROR: Q^2+U^2+V^2>0 but I=0...'
                               write(stdo,*) '    Warn author.'
                               stop
                            endif
                            quvsq_l = quvsq_l / intens_loc(inuu,1)**2
                            if(quvsq_l.gt.1.000001d0) then
                               flag_quv_too_big = .true.
                            endif
                         endif
                      enddo
                   endif
                enddo
             enddo
             !$OMP END DO
             deallocate(intens_loc)
             !$OMP END PARALLEL
          endif
          if(it0.eq.inu00) then
             npixtot_l  = npixtot_t
             npixfine_l = npixfine_t
          endif
          !
          ! Add discrete point-source stars for this wavelength tile (reusing active cell cache)
          !
          if((camera_incl_stars.ne.0).and.(.not.star_sphere)) then
             if(.not.allocated(star_spec).and.(nstars.gt.0)) then
                write(stdo,*) 'WARNING in camera module: Stars not allocated.'
                stop
             endif
             do istar=1,nstars
                call camera_set_ray_stars_pntsrc(istar,x,y,z,dirx,diry,dirz,px,py,distance)
                if((px.ge.camera_zoomcenter_x-camera_image_halfsize_x).and.  &
                   (px.le.camera_zoomcenter_x+camera_image_halfsize_x).and.  &
                   (py.ge.camera_zoomcenter_y-camera_image_halfsize_y).and.  &
                   (py.le.camera_zoomcenter_y+camera_image_halfsize_y)) then
                   idxx = floor((px-(camera_zoomcenter_x-camera_image_halfsize_x))/pdx)+1
                   idxy = floor((py-(camera_zoomcenter_y-camera_image_halfsize_y))/pdy)+1
                   if((idxx.lt.1).or.(idxx.gt.camera_image_nx).or.&
                      (idxy.lt.1).or.(idxy.gt.camera_image_ny)) stop 8309
                   do inu=it0,it1
                      camera_intensity_iquv(inu,1) = &
                           find_starlight_interpol(camera_frequencies(inu),istar)
                      camera_intensity_iquv(inu,2) = 0.
                      camera_intensity_iquv(inu,3) = 0.
                      camera_intensity_iquv(inu,4) = 0.
                   enddo
                   call camera_serial_raytrace(camera_nrfreq,it0,it1,x,y,z,dirx,diry,dirz,distance, &
                                               celldxmin,camera_intensity_iquv,need_celldxmin=.false.)
                   if(camera_localobserver) then
                      factor = pi*(star_r(istar)/distance)**2 / (pdx*pdy)
                   else
                      factor = pi*star_r(istar)**2 / (pdx*pdy)
                   endif
                   camera_rect_image_iquv(idxx,idxy,it0:it1,1) =                      &
                         (1.d0-factor) * camera_rect_image_iquv(idxx,idxy,it0:it1,1) + &
                         factor * camera_intensity_iquv(it0:it1,1)
                   if(camera_stokesvector) then
                      camera_rect_image_iquv(idxx,idxy,it0:it1,2) = &
                         (1.d0-factor) * camera_rect_image_iquv(idxx,idxy,it0:it1,2)
                      camera_rect_image_iquv(idxx,idxy,it0:it1,3) = &
                         (1.d0-factor) * camera_rect_image_iquv(idxx,idxy,it0:it1,3)
                      camera_rect_image_iquv(idxx,idxy,it0:it1,4) = &
                         (1.d0-factor) * camera_rect_image_iquv(idxx,idxy,it0:it1,4)
                   endif
                endif
             enddo
          endif
       enddo
       if(use_bfs) then
          deallocate(split0,bfs_lev)
          if(warn_res_l) camera_warn_resolution = .true.
       endif
       camera_subpixeling_npixtot  = npixtot_l
       camera_subpixeling_npixfine = npixfine_l
       if(flag_quv_too_big) then
          write(stdo,*) 'WARNING: While making an image, I found an instance of Q^2+U^2+V^2>I^2...'
       endif
       !
    else
       !
       ! Find the tau=1 surface (or any tau=tausurf surface)
       !
       backup_nrrefine  = camera_nrrefine
       backup_tracemode = camera_tracemode
       camera_nrrefine  = 0
       camera_tracemode = -3
       !
       nf_tile = sources_cell_cache_max_nf(.false.,camera_tracemode)
       if((nf_tile.le.0).or.(nf_tile.ge.nf_tot)) nf_tile = nf_tot
       warn_tausurf_problem = .false.
       !
       do it0=inu00,inu11,nf_tile
          it1  = min(inu11, it0 + nf_tile - 1)
          nf_t = it1 - it0 + 1
          npixtot_t  = 0
          npixfine_t = 0
          call sources_build_cell_cache(it0,it1,.false.,camera_tracemode)
          !
          cam4_mode = 0
          if((nf_t.eq.1) .and. (radmc_has_avx2_walkers().ne.0) .and. sources_cache_active .and. &
             (sources_cache_inu0.eq.it0) .and. &
             (sources_cache_inu1.eq.it1) .and. (.not.camera_secondorder) .and.              &
             (.not.star_sphere) .and. (.not.camera_diagnostics_subpix) .and.                &
             (.not.allocated(amrray_spheres_r)) .and. (.not.allocated(amrray_spheres_sphidx)) .and. &
             (.not.amrray_selfcheck) .and. (igrid_type.lt.100) .and. (incl_thermbc.eq.0) .and.      &
             (alignment_mode.eq.0) .and. (debug_check_all.eq.0)) then
             if((igrid_coord.ge.100).and.(igrid_coord.lt.200).and.(.not.amr_tree_present).and. &
                (amr_ydim.ne.0).and.(amr_zdim.eq.0).and.allocated(amrray_finegrid_rsq).and.    &
                allocated(amrray_finegrid_th).and.allocated(cam_sph_topq).and.                 &
                allocated(cam_sph_rc).and.(.not.((camera_maxdphi.gt.0.d0).and.dust_2daniso))) then
                cam4_mode = 1
             elseif((igrid_coord.ge.100).and.(igrid_coord.lt.200).and.(.not.amr_tree_present).and. &
                (amr_ydim.ne.0).and.(amr_zdim.ne.0).and.allocated(amrray_finegrid_rsq).and.        &
                allocated(amrray_finegrid_th).and.allocated(amrray_finegrid_ph).and.               &
                allocated(cam_sph_topq).and.allocated(cam_sph_rc).and.                             &
                (.not.((camera_maxdphi.gt.0.d0).and.dust_2daniso))) then
                cam4_mode = 4
             elseif((igrid_coord.lt.100).and.(.not.amr_tree_present)) then
                cam4_mode = 2
             elseif((igrid_coord.lt.100).and.amr_tree_present.and.amrray_leaf_flat_ready) then
                cam4_mode = 3
             endif
          endif
          !
          if(cam4_mode.gt.0) then
             if(abs(pdx-pdy).gt.1.d-6*(pdx+pdy)) then
                write(stdo,*) 'ERROR in camera module: Non-square pixels not allowed.'
                write(stdo,*) '  pdx = ',pdx,', pdy = ' ,pdy
                stop
             endif
             !$OMP PARALLEL DEFAULT(SHARED) &
             !$OMP& PRIVATE(iy_b,ix_b,ix_l,iy_l,k4,p2_mask,px4,py4,tstop4,val4_st,cdx4,xs4,ys4,zs4,ds4,kx4,ky4) &
             !$OMP& REDUCTION(.or.:warn_tausurf_problem) REDUCTION(+:npixtot_t,npixfine_t)
             !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC, 8)
             do iy_b=1,ny2
                do ix_b=1,nx2
                   ix_l = 2*ix_b - 1
                   iy_l = 2*iy_b - 1
                   kx4(1) = ix_l;   ky4(1) = iy_l
                   kx4(2) = ix_l+1; ky4(2) = iy_l
                   kx4(3) = ix_l;   ky4(3) = iy_l+1
                   kx4(4) = ix_l+1; ky4(4) = iy_l+1
                   px4(1) = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                   px4(2) = camera_zoomcenter_x + ((ix_l  )-(0.5d0*(camera_image_nx-1)))*pdx
                   px4(3) = px4(1)
                   px4(4) = px4(2)
                   py4(1) = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                   py4(2) = py4(1)
                   py4(3) = camera_zoomcenter_y + ((iy_l  )-(0.5d0*(camera_image_ny-1)))*pdy
                   py4(4) = py4(3)
                   !
                   ! Pass 1: compute total optical depth for all 4 rays in AVX2
                   !
                   tstop4(1:4) = 1.d91
                   call camera_trace4_quad_cached(cam4_mode, 1, px4, py4, 1, .false., -1.d0, &
                                                  -1, 0.d0, 15, tstop4,                      &
                                                  val4_st, cdx4, xs4, ys4, zs4, ds4)
                   npixtot_t  = npixtot_t  + 4
                   npixfine_t = npixfine_t + 4
                   p2_mask = 0
                   do k4=1,4
                      if(val4_st(1,k4).gt.1.d14*camera_tausurface) warn_tausurf_problem = .true.
                      tstop4(k4) = val4_st(1,k4) - camera_tausurface
                      if(tstop4(k4).gt.0.d0) then
                         p2_mask    = ior(p2_mask, ishft(1, k4-1))
                         npixtot_t  = npixtot_t  + 1
                         npixfine_t = npixfine_t + 1
                      endif
                   enddo
                   xs4(1:4) = -1.d91; ys4(1:4) = -1.d91; zs4(1:4) = -1.d91; ds4(1:4) = -1.d91
                   !
                   ! Pass 2: masked 4-ray AVX2 trace stopping immediately upon crossing taustop
                   !
                   if(p2_mask.ne.0) then
                      call camera_trace4_quad_cached(cam4_mode, 1, px4, py4, 1, .false., -1.d0, &
                                                     -1, 0.d0, p2_mask, tstop4,                 &
                                                     val4_st, cdx4, xs4, ys4, zs4, ds4)
                   endif
                   do k4=1,4
                      camera_rect_image_iquv(kx4(k4),ky4(k4),it0,1) = ds4(k4)
                      if(allocated(camera_tausurface_x)) then
                         camera_tausurface_x(kx4(k4),ky4(k4),it0) = xs4(k4)
                         camera_tausurface_y(kx4(k4),ky4(k4),it0) = ys4(k4)
                         camera_tausurface_z(kx4(k4),ky4(k4),it0) = zs4(k4)
                      endif
                   enddo
                enddo
             enddo
             !$OMP END DO
             !$OMP END PARALLEL
             !
             if((nx_even.lt.camera_image_nx).or.(ny_even.lt.camera_image_ny)) then
                allocate(intens_loc(1:camera_nrfreq,1:4))
                if(nx_even.lt.camera_image_nx) then
                   ix_l = camera_image_nx
                   px_l = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                   do iy_l=1,ny_even
                      py_l = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                      camera_taustop(it0) = 1.d91
                      camera_xstop(it0) = -1.d91; camera_ystop(it0) = -1.d91
                      camera_zstop(it0) = -1.d91; camera_dstop(it0) = -1.d91
                      call camera_compute_one_pixel(camera_nrfreq,it0,it1,px_l,py_l,pdx,pdy, &
                                                    camera_nrrefine,intens_loc,-1,npixtot_t,npixfine_t)
                      if(intens_loc(it0,1).gt.1.d14*camera_tausurface) warn_tausurf_problem = .true.
                      camera_taustop(it0) = intens_loc(it0,1) - camera_tausurface
                      camera_xstop(it0) = -1.d91; camera_ystop(it0) = -1.d91
                      camera_zstop(it0) = -1.d91; camera_dstop(it0) = -1.d91
                      if(camera_taustop(it0).gt.0.d0) then
                         call camera_compute_one_pixel(camera_nrfreq,it0,it1,px_l,py_l,pdx,pdy, &
                                                       camera_nrrefine,intens_loc,-1,npixtot_t,npixfine_t)
                      endif
                      camera_rect_image_iquv(ix_l,iy_l,it0,1) = camera_dstop(it0)
                      if(allocated(camera_tausurface_x)) then
                         camera_tausurface_x(ix_l,iy_l,it0) = camera_xstop(it0)
                         camera_tausurface_y(ix_l,iy_l,it0) = camera_ystop(it0)
                         camera_tausurface_z(ix_l,iy_l,it0) = camera_zstop(it0)
                      endif
                   enddo
                endif
                if(ny_even.lt.camera_image_ny) then
                   iy_l = camera_image_ny
                   py_l = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                   do ix_l=1,camera_image_nx
                      px_l = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                      camera_taustop(it0) = 1.d91
                      camera_xstop(it0) = -1.d91; camera_ystop(it0) = -1.d91
                      camera_zstop(it0) = -1.d91; camera_dstop(it0) = -1.d91
                      call camera_compute_one_pixel(camera_nrfreq,it0,it1,px_l,py_l,pdx,pdy, &
                                                    camera_nrrefine,intens_loc,-1,npixtot_t,npixfine_t)
                      if(intens_loc(it0,1).gt.1.d14*camera_tausurface) warn_tausurf_problem = .true.
                      camera_taustop(it0) = intens_loc(it0,1) - camera_tausurface
                      camera_xstop(it0) = -1.d91; camera_ystop(it0) = -1.d91
                      camera_zstop(it0) = -1.d91; camera_dstop(it0) = -1.d91
                      if(camera_taustop(it0).gt.0.d0) then
                         call camera_compute_one_pixel(camera_nrfreq,it0,it1,px_l,py_l,pdx,pdy, &
                                                       camera_nrrefine,intens_loc,-1,npixtot_t,npixfine_t)
                      endif
                      camera_rect_image_iquv(ix_l,iy_l,it0,1) = camera_dstop(it0)
                      if(allocated(camera_tausurface_x)) then
                         camera_tausurface_x(ix_l,iy_l,it0) = camera_xstop(it0)
                         camera_tausurface_y(ix_l,iy_l,it0) = camera_ystop(it0)
                         camera_tausurface_z(ix_l,iy_l,it0) = camera_zstop(it0)
                      endif
                   enddo
                endif
                deallocate(intens_loc)
             endif
          else
             !$OMP PARALLEL DEFAULT(SHARED) &
             !$OMP& PRIVATE(iy_l,ix_l,px_l,py_l,inuu,intens_loc,need_pass2) &
             !$OMP& REDUCTION(.or.:warn_tausurf_problem) REDUCTION(+:npixtot_t,npixfine_t)
             allocate(intens_loc(1:camera_nrfreq,1:4))
             !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC, 16)
             do iy_l=1,camera_image_ny
                do ix_l=1,camera_image_nx
                   px_l = camera_zoomcenter_x + ((ix_l-1)-(0.5d0*(camera_image_nx-1)))*pdx
                   py_l = camera_zoomcenter_y + ((iy_l-1)-(0.5d0*(camera_image_ny-1)))*pdy
                   camera_taustop(it0:it1) = 1d91
                   camera_xstop(it0:it1)   = -1d91
                   camera_ystop(it0:it1)   = -1d91
                   camera_zstop(it0:it1)   = -1d91
                   camera_dstop(it0:it1)   = -1d91
                   !
                   ! Pass 1: compute total optical depth
                   !
                   call camera_compute_one_pixel(camera_nrfreq,it0,it1,px_l,py_l,pdx,pdy, &
                                                 camera_nrrefine,intens_loc,-1,           &
                                                 npixtot_t,npixfine_t)
                   need_pass2 = .false.
                   do inuu=it0,it1
                      if(intens_loc(inuu,1).gt.1d14*camera_tausurface) then
                         warn_tausurf_problem = .true.
                      endif
                      camera_taustop(inuu) = intens_loc(inuu,1) - camera_tausurface
                      if(camera_taustop(inuu).gt.0.d0) need_pass2 = .true.
                   enddo
                   camera_xstop(it0:it1) = -1d91
                   camera_ystop(it0:it1) = -1d91
                   camera_zstop(it0:it1) = -1d91
                   camera_dstop(it0:it1) = -1d91
                   !
                   ! Pass 2: only trace if tau_tot > tausurface for at least one frequency
                   !
                   if(need_pass2) then
                      call camera_compute_one_pixel(camera_nrfreq,it0,it1,px_l,py_l,pdx,pdy, &
                                                    camera_nrrefine,intens_loc,-1,           &
                                                    npixtot_t,npixfine_t)
                   endif
                   camera_rect_image_iquv(ix_l,iy_l,it0:it1,1) = camera_dstop(it0:it1)
                   if(allocated(camera_tausurface_x)) then
                      camera_tausurface_x(ix_l,iy_l,it0:it1) = camera_xstop(it0:it1)
                      camera_tausurface_y(ix_l,iy_l,it0:it1) = camera_ystop(it0:it1)
                      camera_tausurface_z(ix_l,iy_l,it0:it1) = camera_zstop(it0:it1)
                   endif
                enddo
             enddo
             !$OMP END DO
             deallocate(intens_loc)
             !$OMP END PARALLEL
          endif
          if(it0.eq.inu00) then
             npixtot_l  = npixtot_t
             npixfine_l = npixfine_t
          endif
       enddo
       camera_subpixeling_npixtot  = npixtot_l
       camera_subpixeling_npixfine = npixfine_l
       !
       if(warn_tausurf_problem) then
          write(stdo,*) 'WARNING: The optical depth exceeded 1d14*tausurface, so the tau surface determination may go wrong.'
       endif
       !
       camera_nrrefine  = backup_nrrefine
       camera_tracemode = backup_tracemode
    endif
  end subroutine camera_make_rect_image_sub
  !
end subroutine camera_make_rect_image


!-------------------------------------------------------------------------
!                              WRITE THE IMAGE
!-------------------------------------------------------------------------
subroutine camera_write_image(img,ifill,noclip)
  implicit none
  character*80 :: filename,base,ext
  integer :: ix,iy,img,iinu,is,ns
  integer :: ifill
  logical, optional :: noclip
  logical :: donoclip
  double precision :: dummy(1:4)
  integer(kind=8) :: iformat, nn, kk
  !
  ! Interpret the noclip
  !
  donoclip = .false.
  if(present(noclip)) then
     donoclip = noclip
  endif
  !
  ! Open file
  !
  if(stdo.eq.6) then
     !
     ! Current radmc run is not a child process 
     ! So write output to a file  (otherwise to standard out)
     !
     if(img.le.0) then
        !
        ! A single image
        !
        if(writeimage_unformatted) then
           if(rto_style.eq.2) then
              open(unit=fflo,file='image.uout',form='unformatted')
           else
              open(unit=fflo,file='image.bout',status='replace',access='stream')
           endif
        else
           filename = 'image.out'
           open(unit=fflo,file=trim(filename),status='replace')
        endif
     else
        !
        ! One of a set of images
        !
        base='image_'
        if(writeimage_unformatted) then
           if(rto_style.eq.2) then
              ext ='.uout'
              if(ifill.le.0) then
                 call make_indexed_filename(base,img,ext,filename)
              else
                 call make_indexed_filename_fill(base,img,ext,filename,ifill)
              endif
              open(unit=fflo,file=filename,form='unformatted')
           else
              ext ='.bout'
              if(ifill.le.0) then
                 call make_indexed_filename(base,img,ext,filename)
              else
                 call make_indexed_filename_fill(base,img,ext,filename,ifill)
              endif
              open(unit=fflo,file=filename,status='replace',access='stream')
           endif
        else
           ext ='.out'
           if(ifill.le.0) then
              call make_indexed_filename(base,img,ext,filename)
           else
              call make_indexed_filename_fill(base,img,ext,filename,ifill)
           endif
           open(unit=fflo,file=trim(filename),status='replace')
        endif
     endif
  else
     !
     ! Current radmc run is a child process, so the image must
     ! be written to standard out. Check if fflo is indeed 6.
     !
     if(fflo.ne.6) then
        write(stdo,*) 'ERROR: fflo.ne.6 while stdo.ne.6'
        stop
     endif
  endif
  !
  ! Decide how many of the Stokes components we have to write
  !
  if(camera_stokesvector) then
     ns=4
  else
     ns=1
  endif
  !
  ! Now decide whether unformatted or formatted
  !
  if(writeimage_unformatted) then
     if (rto_style.eq.2) then
         !
         ! Unformatted output (F77-Unformatted output, faster, more compact)
         !
         if(camera_stokesvector) then
            if(camera_localobserver) then
               write(fflo) 4           ! Format number: size units in radian (angular) + Stokes
            else
               write(fflo) 3           ! Format number: size units in cm (spatial size) + Stokes
            endif
         else
            if(camera_localobserver) then
               write(fflo) 2           ! Format number: size units in radian (angular)
            else
               write(fflo) 1           ! Format number: size units in cm (spatial size)
            endif
         endif
         write(fflo) camera_image_nx,camera_image_ny
         write(fflo) camera_nrfreq
         write(fflo) 2.d0*camera_image_halfsize_x/(1.d0*camera_image_nx), &
              2.d0*camera_image_halfsize_y/(1.d0*camera_image_ny)
         write(fflo) (1d4*cc/camera_frequencies(iinu),iinu=1,camera_nrfreq)
         do iinu=1,camera_nrfreq
            do is=1,ns
               write(fflo) ((camera_rect_image_iquv(ix,iy,iinu,is),  &
                         ix=1,camera_image_nx),iy=1,camera_image_ny)
            enddo
         enddo
      else
         !
         ! DEFAULT: Unformatted output (C-compliant binary output, faster, more compact)
         !
         if(camera_stokesvector) then
            if(camera_localobserver) then
                iformat = 4           ! Format number: size units in radian (angular) + Stokes
            else
                iformat = 3           ! Format number: size units in cm (spatial size) + Stokes
            endif
         else
            if(camera_localobserver) then
                iformat = 2           ! Format number: size units in radian (angular)
            else
                iformat = 1           ! Format number: size units in cm (spatial size)
            endif
         endif
         write(fflo) iformat
         nn = camera_image_nx
         kk = camera_image_ny
         write(fflo) nn, kk
         nn = camera_nrfreq
         write(fflo) nn
         write(fflo) 2.d0*camera_image_halfsize_x/(1.d0*camera_image_nx), &
              2.d0*camera_image_halfsize_y/(1.d0*camera_image_ny)
         write(fflo) (1d4*cc/camera_frequencies(iinu),iinu=1,camera_nrfreq)
         do iinu=1,camera_nrfreq
            do is=1,ns
               write(fflo) ((camera_rect_image_iquv(ix,iy,iinu,is),  &
                         ix=1,camera_image_nx),iy=1,camera_image_ny)
            enddo
         enddo
      endif
  else
     !
     ! Standard: write it formatted way
     !
     if(camera_stokesvector) then
        if(camera_localobserver) then
           write(fflo,*) 4           ! Format number: size units in radian (angular)
        else
           write(fflo,*) 3           ! Format number: size units in cm (spatial size)
        endif
     else
        if(camera_localobserver) then
           write(fflo,*) 2           ! Format number: size units in radian (angular)
        else
           write(fflo,*) 1           ! Format number: size units in cm (spatial size)
        endif
     endif
     write(fflo,*) camera_image_nx,camera_image_ny
     write(fflo,*) camera_nrfreq
     write(fflo,*) 2.d0*camera_image_halfsize_x/(1.d0*camera_image_nx), &
          2.d0*camera_image_halfsize_y/(1.d0*camera_image_ny)
     write(fflo,320) (1d4*cc/camera_frequencies(iinu),iinu=1,camera_nrfreq)
320  format(E21.14)
     write(fflo,*) ' '
     if(stdo.eq.6) then
        !
        ! Parallel lock-free buffered ASCII stream write (fast IEEE-754 C formatter, exact E21.14)
        !
        close(fflo)
        open(unit=fflo,file=trim(filename),status='old',position='append', &
             access='stream',form='unformatted')
        block
           character(len=1), parameter :: nl = new_line('a')
           character(len=22), allocatable :: sbuf(:,:)
           character(len=89), allocatable :: qbuf(:,:)
           integer(c_int) :: nxc, noclip_c
           logical :: par_fmt
           nxc      = int(camera_image_nx, c_int)
           noclip_c = merge(1_c_int, 0_c_int, donoclip)
           par_fmt  = (camera_image_nx * camera_image_ny .ge. 4096)
           if(ns.eq.1) then
              allocate(sbuf(1:camera_image_nx,1:camera_image_ny))
              !$OMP PARALLEL IF(par_fmt) DEFAULT(SHARED) PRIVATE(iinu,iy)
              do iinu=1,camera_nrfreq
                 !$OMP DO SCHEDULE(STATIC)
                 do iy=1,camera_image_ny
                    call radmc_fmt_e21_14_row(nxc, noclip_c, &
                         camera_rect_image_iquv(1,iy,iinu,1), sbuf(1,iy))
                 enddo
                 !$OMP END DO
                 !$OMP SINGLE
                 write(fflo) sbuf, ' ' // nl
                 !$OMP END SINGLE
              enddo
              !$OMP END PARALLEL
              deallocate(sbuf)
           else
              allocate(qbuf(1:camera_image_nx,1:camera_image_ny))
              !$OMP PARALLEL IF(par_fmt) DEFAULT(SHARED) PRIVATE(iinu,iy)
              do iinu=1,camera_nrfreq
                 !$OMP DO SCHEDULE(STATIC)
                 do iy=1,camera_image_ny
                    call radmc_fmt_e21_14_stokes_row(nxc, noclip_c,        &
                         camera_rect_image_iquv(1,iy,iinu,1),              &
                         camera_rect_image_iquv(1,iy,iinu,2),              &
                         camera_rect_image_iquv(1,iy,iinu,3),              &
                         camera_rect_image_iquv(1,iy,iinu,4), qbuf(1,iy))
                 enddo
                 !$OMP END DO
                 !$OMP SINGLE
                 write(fflo) qbuf, ' ' // nl
                 !$OMP END SINGLE
              enddo
              !$OMP END PARALLEL
              deallocate(qbuf)
           endif
        end block
     else
        do iinu=1,camera_nrfreq
           do iy=1,camera_image_ny
              do ix=1,camera_image_nx
                 if(ns.eq.1) then
                    if((camera_rect_image_iquv(ix,iy,iinu,1).gt.1d-97).or.donoclip) then
                       write(fflo,333) camera_rect_image_iquv(ix,iy,iinu,1)
333                    format(E21.14)
                    else
                       write(fflo,*) 0.d0
                    endif
                 else
                    dummy(1:4) = camera_rect_image_iquv(ix,iy,iinu,1:4)
                    do is=1,ns
                       if((abs(dummy(is)).le.1d-97).and.(.not.donoclip)) then
                          dummy(is) = 0.d0
                       endif
                    enddo
                    write(fflo,334) dummy(1:4)
334                 format(4(E21.14,1X))
                 endif
              enddo
           enddo
           write(fflo,*) ' '
        enddo
     endif
  endif
  if(stdo.eq.6) then
     !
     ! Output went to file, so close that file
     !
     close(fflo)
  else
     !
     ! Output went to standard output, so flush this
     !
     call flush(fflo)
  endif
  !
end subroutine camera_write_image


!-------------------------------------------------------------------------
!                  MAKE A SPECTRUM USING THE IMAGES
!
! This routine calls the make image routine at all frequencies and
! integrates these to make the spectrum. It can do it the simple
! way (just making rectangular images and integrating over them), or
! with aperture information (approximated as a circular mask with
! a wavelength-dependent size given in the aperture_info.inp file).
! Note, however, that the use of the aperture may make the routine
! slower in some cases.
!
! Be sure to have set the following variables to the appropriate values:
!  camera_incl_stars                Put to 1 for full SED with starlight
!  camera_pointing_position(1:3)    As with images
!  camera_image_halfsize_x,y        This is the size of the image 
!                                   in which the fluxes are computed for
!                                   the spectrum
!  camera_zoomcenter_x,y            As with images
!  camera_pointing_degr_*           As with images
!  camera_refine_criterion          As with images
!  camera_observer_degr_theta       As with images
!  camera_observer_degr_phi         As with images
!  camera_use_aperture_info         =.false. --> Integrates square image
!                                   =.true.  --> Uses aperture
!  
!-------------------------------------------------------------------------
subroutine camera_make_spectrum()
  use constants_module
  implicit none
  integer :: inu,backup_nrrefine,ierr,backup_nrfreq
  integer :: backup_lines_mode
  double precision :: pdx,pdy,factor,r_colarea,r,eps,hsx_bk,hsy_bk
  double precision, allocatable :: backup_freq(:),backup_spectrum_iquv(:,:)
  double precision, allocatable :: mask(:,:)
  integer :: ix,iy,apinu
  integer :: iact
  logical :: redo
  !
  ! Check
  !
  if(rt_incl_lines.and.(lines_maxshift.le.0.d0)) then
     write(stdo,*) 'INTERNAL ERROR in lines: lines_maxshift variable not set'
     stop
  endif
  if(igrid_coord.eq.10) then
     write(stdo,*) 'ERROR: In 1-D plane-parallel mode the spectrum mode is not'
     write(stdo,*) '       available, because for an infinitely large slab'
     write(stdo,*) '       it anyway does not have meaning. Instead you should'
     write(stdo,*) '       make multi-wavelength 1x1-pixel images to get the'
     write(stdo,*) '       frequency-dependent intensity.'
     stop
  endif
  if(igrid_coord.eq.20) then
     write(stdo,*) 'ERROR: In 2-D pencil-parallel mode the spectrum mode is not'
     write(stdo,*) '       available, because for an infinitely long slab'
     write(stdo,*) '       it anyway does not have meaning. Instead you should'
     write(stdo,*) '       make multi-wavelength 1xN-pixel images to get the'
     write(stdo,*) '       frequency-dependent intensity.'
     stop
  endif
  if((camera_nrfreq.le.0).or.(.not.allocated(camera_frequencies))) then
     write(stdo,*) 'ERROR: Somehow the frequencies for the spectrum are not set.'
     stop
  endif
  if(camera_localobserver) then
     write(stdo,*) 'ABORTING: For the moment we do not allow the making of a spectrum'
     write(stdo,*) '          in the local observer mode. Use observer at infinity mode,'
     write(stdo,*) '          for instance by specifying the incl and phi on the '
     write(stdo,*) '          command line and setting the image size with sizeau or sizepc.'
     stop
  endif
  if((((scattering_mode.ne.0).and.(.not.camera_scatsrc_allfreq)).or.   &
      camera_secondorder).and.(lines_mode.lt.-1).and.rt_incl_lines) then
     write(stdo,*)    '===> Warning: Combination of modes that may make RADMC-3D very slow... Here is why:'
     if((scattering_mode.ne.0).and.(.not.camera_scatsrc_allfreq)) then
        write(stdo,*) '     You are including dust scattering (doing it freq-by-freq), which means that'
     else
        if(camera_catch_doppler_line) then
           write(stdo,*) '     You are using the doppler catching mode, which requires second order '
           write(stdo,*) '     integration of the RT equation, which (for memory reasons) means that'
        else
           write(stdo,*) '     You are using second order integration of the RT equation,'
           write(stdo,*) '     which (for memory reasons) means that:'
        endif
     endif
     write(stdo,*) '     RADMC-3D must make one image for each frequency at a time to compute each '
     write(stdo,*) '     point of the spectrum. At the same time you use on-the-fly computation of'
     write(stdo,*) '     the line level populations, which are not stored. If you have 100 frequencies'
     write(stdo,*) '     in your spectrum, this means that 100 times an image is made, and a 100 times'
     write(stdo,*) '     the populations are RECALCULATED. If the population calculation is heavy, this'
     write(stdo,*) '     means that you waste a huge amount of time. You may want to calculate these'
     write(stdo,*) '     populations ONCE and store them, which can be done using a positive lines_mode'
     write(stdo,*) '     number (see manual). This may require a lot of memory if you have a molecule'
     write(stdo,*) '     with many levels. To overcome this, you can tell RADMC-3D to store only a subset'
     write(stdo,*) '     of the computed level populations: Only those related to the line you wish to'
     write(stdo,*) '     model. See manual.'
  endif
  !
  ! Make a backup of the camera_nrrefine, and set camera_nrrefine to infinity
  !
  backup_nrrefine = camera_nrrefine 
  camera_nrrefine = 10000
  !
  ! Set some other values
  !
  camera_localobserver = .false.      ! Spectra only for observer at infinity for now
  camera_tracemode = 1
  camera_nrrefine = 100
  !
  ! Check if the aperture file is present and read if needed
  !
  if(camera_use_aperture_info) then
     !
     ! Read the file aperture_info.inp
     ! 
     call camera_read_aperture_info()
     if(.not.allocated(camera_aperture_freq)) stop 8341
     if(.not.allocated(camera_aperture_radius_collectarea)) stop 8342
     !
     ! Check if the current wavelengths are all within range
     !
     if((max(camera_frequencies(1),camera_frequencies(camera_nrfreq)).gt.           &
         max(camera_aperture_freq(1),camera_aperture_freq(camera_aperture_nf))).or. &
        (min(camera_frequencies(1),camera_frequencies(camera_nrfreq)).lt.           &
         min(camera_aperture_freq(1),camera_aperture_freq(camera_aperture_nf)))) then
        write(stdo,*) 'ERROR while making spectrum with aperture information:'
        write(stdo,*) '      The aperture information does not cover all wavelengths'
        write(stdo,*) '      that are to be used for the spectrum.'
        stop
     endif
  endif
  !
  ! If the dust emission is included, then make sure the dust data,
  ! density and temperature are read. If yes, do not read again.
  !
  if(rt_incl_dust) then
     call read_dustdata(1)
     call read_dust_density(1)
     call read_dust_temperature(1)
     if(alignment_mode.ne.0) then
        call aligned_grains_init(1)
     endif
  endif
  !
  ! If line emission is included, then make sure the line data are
  ! read. If yes, then do not read it again.
  !
  if(rt_incl_lines) then
     call read_lines_all(1)
  endif
  !
  ! Now switch between different methods of making the spectrum
  !
  if(.not.camera_use_aperture_info) then
     !
     ! Simplest form of spectrum
     ! 
     ! It has turned out that under some circumstances this may
     ! lead to bad results because the sub-pixeling may accidently skip
     ! certain important parts of the image. Instead, I now decided
     ! to keep the camera_image_nx and camera_image_ny unchanged.
     ! 15.09.2016
     !
     ! Init or re-init the camera
     !
     call camera_init()
     !
     ! Set some values
     !
     pdx = 2*camera_image_halfsize_x / (1.d0*camera_image_nx)
     pdy = 2*camera_image_halfsize_y / (1.d0*camera_image_ny)
     !
     ! Make the 2x2 pixel images
     !
     call camera_make_rect_image(0)
     !
     ! Now make the spectrum at 1 parsec distance
     !
     factor = pdx*pdy/(parsec**2)
     do inu=1,camera_nrfreq
        camera_spectrum_iquv(inu,1:4) = 0.d0
        do iy=1,camera_image_ny
           do ix=1,camera_image_nx
              camera_spectrum_iquv(inu,1:4) = camera_spectrum_iquv(inu,1:4) + &
                   camera_rect_image_iquv(ix,iy,inu,1:4) * factor
           enddo
        enddo
     enddo
     !
     ! Restore the camera_nrrefine and the image nx,ny to their original value
     ! 
     camera_nrrefine = backup_nrrefine 
  else
     !
     ! Use the aperture information to make the spectrum
     !
     ! Use the nx,ny as in the images, but check that they are not too small.
     !
     if((camera_image_nx.lt.10).or.(camera_image_ny.lt.10)) then
        write(stdo,*) 'ERROR in camera module while making spectrum:'
        write(stdo,*) '      Taking npix less than 10 in either direction '
        write(stdo,*) '      is bound to yield wrong results.'
        write(stdo,*) '      nx,ny = ',camera_image_nx,camera_image_ny
        stop
     endif
     !
     ! Now make a separate image for each wavelength, where the size of the image is
     ! tuned to the size of the circular collecting area. 
     !
     ! We must first "fool" the imaging routine in thinking that we have only 1 frequency.
     ! So we must make a backup of the camera_frequencies() array and also allocate
     ! memory for the spectrum.
     !
     ! For 1 <= lines_mode <= 9 we must also tell the imaging routine that the
     ! level populations have already been calculated, and calculate them here.
     ! Otherwise the imaging routine will recalculate the populations every time
     ! again, which is very time-consuming for e.g. LVG or opt. thin. populations.
     !
     allocate(backup_freq(1:camera_nrfreq),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in spectrum: could not allocate backup_freq() array'
        stop
     endif
     allocate(backup_spectrum_iquv(1:camera_nrfreq,1:4),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in spectrum: could not allocate backup_spectrum_iquv() array'
        stop
     endif
     backup_spectrum_iquv(:,:) = -1d33     ! Purposely put to unphysical value, for check
     backup_freq(:) = camera_frequencies(:)
     backup_nrfreq  = camera_nrfreq
     backup_lines_mode = lines_mode
     !
     ! So if 1 <= lines_mode <= 9 we calculate the populations beforehand and
     ! put lines_mode to lines_mode=50, which means that the imaging routine
     ! will simply use the level populations that are present.
     !
     if(rt_incl_lines.and.(lines_mode.ge.1).and.(lines_mode.le.9)) then
        !
        ! Level subset selection and computation of the populations
        !
        if(lines_autosubset) then
           !
           ! If requested, do an automatic subset selection of the
           ! molecular levels
           ! 
           call lines_automatic_subset_selection(camera_nrfreq,     &
                camera_frequencies,1,camera_nrfreq,lines_maxshift,  &
                redo)
           !
           ! Now force a recomputation of the populations, unless
           ! "redo" is .false., meaning that we have the same
           ! levels as before (and thus the population as computed
           ! before must be still correct). Note that if there
           ! exists no lines_levelpop() array, then redo will also
           ! be .true.
           !
           if(redo) then
              iact=2
           else
              iact=1
           endif
           call lines_compute_and_store_local_populations(iact)
        else
           !
           ! Subset is not automatically selected. So either it has
           ! been selected manually or not at all (in which case the
           ! "subset" is the full set of levels).
           !
           write(stdo,*) 'Will store level populations for all levels or ',   &
                'for a manually (in lines.inp) selected subset of levels.'
           !
           ! Compute the populations if they have not yet been
           ! computed beforehand
           !
           call lines_compute_and_store_local_populations(1)
           !
        endif
        !
        ! Set lines_mode to 50 (a backup has been made, so it will be
        ! restored)
        !
        lines_mode = 50
     endif
     !
     ! From now on we will do things 1 frequency at a time
     !
     camera_nrfreq  = 1
     !
     ! Make a circular mask
     !
     allocate(mask(camera_image_nx,camera_image_ny),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in spectrum: could not allocate mask() array'
        stop
     endif
     do iy=1,camera_image_ny
        do ix=1,camera_image_nx
           r = sqrt( ((ix-0.5d0-0.5d0*camera_image_nx)/(0.5d0*camera_image_nx))**2 + &
                     ((iy-0.5d0-0.5d0*camera_image_ny)/(0.5d0*camera_image_ny))**2 )
           if(r.le.1.d0) then
              mask(ix,iy) = 1.d0
           else
              mask(ix,iy) = 0.d0
           endif
        enddo
     enddo
     !
     ! Re-init the camera, now making it think that we have just 1 frequency
     !
     call camera_init()
     !
     ! Perhaps not necessary, but let us backup the image half-sizes
     !
     hsx_bk = camera_image_halfsize_x
     hsy_bk = camera_image_halfsize_y
     !
     ! Now a loop over all frequencies
     !
     do inu=1,backup_nrfreq
        !
        ! Set frequency for this image
        !
        camera_frequencies(1) = backup_freq(inu)
        !
        ! Now interpolate the aperture size from the tables
        ! Use logarithmic interpolation, which preserves
        ! the powerlaw character of the beam size as a
        ! function of wavelength.
        !
        call hunt(camera_aperture_freq,camera_aperture_nf, &
                  camera_frequencies(1),apinu)
        if((apinu.lt.1).or.(apinu.ge.camera_aperture_nf)) then
           write(stdo,*) 'INTERNAL ERROR in spectrum: aperture index out of range...'
           stop 6398
        endif
        eps = (log(camera_frequencies(1))-log(camera_aperture_freq(apinu))) / &
              (log(camera_aperture_freq(apinu+1))-log(camera_aperture_freq(apinu)))
        if((eps.lt.0.d0).or.(eps.gt.1.d0)) stop 6399
        r_colarea = exp((1.d0-eps) * log(camera_aperture_radius_collectarea(apinu)) + &
                    eps * log(camera_aperture_radius_collectarea(apinu+1)))
        !
        ! Convert this radius from arcsec into cm for this image, using the
        ! distance specified by the observer
        !
        r_colarea = r_colarea * AU * camera_observer_distance_pc
        !
        ! Set the size of the image
        !
        camera_image_halfsize_x = r_colarea
        camera_image_halfsize_y = r_colarea
        !
        ! Set the pixel sizes
        !
        pdx = 2*r_colarea / (1.d0*camera_image_nx)
        pdy = 2*r_colarea / (1.d0*camera_image_ny)
        !
        ! Make the image
        !
        call camera_make_rect_image(0)
        !
        ! Now compute the flux at 1 parsec distance, using the mask
        !
        factor = pdx*pdy/(parsec**2)
        backup_spectrum_iquv(inu,1) = 0.d0
        do iy=1,camera_image_ny
           do ix=1,camera_image_nx
              if(camera_stokesvector) then
                 backup_spectrum_iquv(inu,1:4) = backup_spectrum_iquv(inu,1:4) + &
                      mask(ix,iy)*camera_rect_image_iquv(ix,iy,1,1:4) * factor
              else
                 backup_spectrum_iquv(inu,1) = backup_spectrum_iquv(inu,1) + &
                      mask(ix,iy)*camera_rect_image_iquv(ix,iy,1,1) * factor
              endif
           enddo
        enddo
     enddo
     !
     ! Reset the camera frequencies
     !
     camera_nrfreq = backup_nrfreq
     camera_frequencies(:) = backup_freq(:)
     !
     ! Restore lines_mode
     !
     lines_mode = backup_lines_mode
     !
     ! Re-init camera, to get the right nr of frequencies 
     ! in the arrays back again.
     !
     call camera_init()
     !
     ! Now reinstall the frequencies and copy the spectrum
     !
     camera_frequencies(:) = backup_freq(:)
     camera_spectrum_iquv(:,:) = backup_spectrum_iquv(:,:)
     !
     ! Perhaps not necessary, but let us restore the image half-sizes
     !
     camera_image_halfsize_x = hsx_bk
     camera_image_halfsize_y = hsy_bk
     !
  endif
  !
  ! Deallocate stuff
  !
  if(allocated(backup_freq)) deallocate(backup_freq)
  if(allocated(backup_spectrum_iquv)) deallocate(backup_spectrum_iquv)
  if(allocated(mask)) deallocate(mask)
  !
end subroutine camera_make_spectrum



!--------------------------------------------------------------------------
!                         WRITE THE SPECTRUM 
!--------------------------------------------------------------------------
subroutine camera_write_spectrum()
  use constants_module
  implicit none
  integer :: inu
  double precision :: lambda
  !
  ! Open file
  !
  if(stdo.eq.6) then
     !
     ! Current radmc run is not a child process 
     ! So write output to a file  (otherwise to standard out)
     !
     open(unit=fflo,file='spectrum.out')
  else
     !
     ! Current radmc run is a child process, so the spectrum must
     ! be written to standard out. Check if fflo is indeed 6.
     !
     if(fflo.ne.6) then
        write(stdo,*) 'ERROR: fflo.ne.6 while stdo.ne.6'
        stop
     endif
  endif
  !
  ! Now write
  !
  if(camera_stokesvector) then
     write(fflo,*) 3                             ! Format number
  else
     write(fflo,*) 1                             ! Format number
  endif
  write(fflo,*) camera_nrfreq
  write(fflo,*) ' '
  do inu=1,camera_nrfreq
     lambda = 1d4*cc/camera_frequencies(inu)
     if(camera_stokesvector) then
        if(camera_spectrum_iquv(inu,1).gt.1.d-97) then
           write(fflo,11) lambda,camera_spectrum_iquv(inu,1),&
                camera_spectrum_iquv(inu,2),&
                camera_spectrum_iquv(inu,3),&
                camera_spectrum_iquv(inu,4)
        else
           write(fflo,11) lambda,0.d0,0.d0,0.d0,0.d0
        endif
     else
        if(camera_spectrum_iquv(inu,1).gt.1.d-97) then
           write(fflo,10) lambda,camera_spectrum_iquv(inu,1)
        else
           write(fflo,10) lambda,0.d0
        endif
     endif
  enddo
10 format(E21.13,1X,E21.13)
11 format(E21.13,1X,E21.13,1X,E21.13,1X,E21.13,1X,E21.13)
  !
  ! Now close file or flush output
  !
  if(stdo.eq.6) then
     !
     ! Output went to file, so close that file
     !
     close(1)
  else
     !
     ! Output went to standard output, so flush this
     !
     call flush(fflo)
  endif
  !
end subroutine camera_write_spectrum



!--------------------------------------------------------------------------
!                      READ THE APERTURE INFORMATION
!--------------------------------------------------------------------------
subroutine camera_read_aperture_info()
  implicit none
  logical :: fex
  integer :: iformat,ierr,inu
  !
  ! Check that the distance is set
  !
  if(camera_observer_distance_pc.eq.0.d0) then
     write(stdo,*) 'ERROR: When using the aperture information, please'
     write(stdo,*) '       also specify the distance with dpc on the command line.'
     stop
  endif
  !
  ! First check if the file is present
  !
  inquire(file='aperture_info.inp',exist=fex)
  if(.not.fex) then
     write(stdo,*) 'ERROR: No file aperture_info.inp found.'
     stop
  endif
  !
  ! If some aperture stuff is already allocated, then deallocate
  !
  if(allocated(camera_aperture_freq)) deallocate(camera_aperture_freq)
  if(allocated(camera_aperture_radius_collectarea)) deallocate(camera_aperture_radius_collectarea)
  !
  ! Now open the file
  !
  open(unit=1,file='aperture_info.inp')
  read(1,*) iformat
  if(iformat.eq.1) then
     !
     ! With iformat==1 the radius of the collecting area as a function of
     ! wavelength is given.
     !
     read(1,*) camera_aperture_nf
     allocate(camera_aperture_freq(1:camera_aperture_nf),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in aperture information reading: could not allocate array'
        stop
     endif
     allocate(camera_aperture_radius_collectarea(1:camera_aperture_nf),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in aperture information reading: could not allocate array'
        stop
     endif
     do inu=1,camera_aperture_nf
        read(1,*) camera_aperture_freq(inu),camera_aperture_radius_collectarea(inu)
        camera_aperture_freq(inu) = 1d4*cc/camera_aperture_freq(inu) ! Convert to Hz
     enddo
     !
     ! Check that the frequencies are monotonic
     !
     if(camera_aperture_freq(camera_aperture_nf).gt.camera_aperture_freq(1)) then
        !
        ! Check monotonicity
        !
        do inu=2,camera_aperture_nf
           if(camera_aperture_freq(inu).le.camera_aperture_freq(inu-1)) then
              write(stdo,*) 'ERROR in aperture_info.inp file:'
              write(stdo,*) '      wavelengths not monotonic.'
              stop
           endif
        enddo
        !
        ! Just for safety, expand the range a tiny bit
        !
        camera_aperture_freq(1)                   = 0.999999d0 * camera_aperture_freq(1)
        camera_aperture_freq(camera_aperture_nf)  = 1.000001d0 * camera_aperture_freq(camera_aperture_nf)
     else
        !
        ! Check monotonicity
        !
        do inu=2,camera_aperture_nf
           if(camera_aperture_freq(inu).ge.camera_aperture_freq(inu-1)) then
              write(stdo,*) 'ERROR in aperture_info.inp file:'
              write(stdo,*) '      wavelengths not monotonic.'
              stop
           endif
        enddo
        !
        ! Just for safety, expand the range a tiny bit
        !
        camera_aperture_freq(1)                   = 1.000001d0 * camera_aperture_freq(1)
        camera_aperture_freq(camera_aperture_nf)  = 0.999999d0 * camera_aperture_freq(camera_aperture_nf)
     endif
  else
     write(stdo,*) 'ERROR: For now ',iformat,' is not known in aperture_info.inp'
     stop
  endif
  close(1)
  !
end subroutine camera_read_aperture_info



!----------------------------------------------------------------------------
!                  RAY TRACING IN GPU-PARALLELIZABLE WAY
!
! This routine is meant to emulate the way a GPU can parallelize the ray-
! tracing in frequency. 
!----------------------------------------------------------------------------
subroutine camera_ray1d_raytrace(nrfreq,x,y,z,dx,dy,dz,distance,celldxmin,&
                                   intensity)
  implicit none
  double precision :: x,y,z,dx,dy,dz,dum,distance,celldxmin
  double precision :: freq,alpnu,jnu,alpha_a,dummy,expt,temp,src
  integer :: ispec,nrfreq,deepestlevel
  integer :: inu,levelnext,is
  logical :: arrived
  double precision :: intensity(nrfreq)
  double precision :: rlen,cosp,sinp,cost,sint,vx,vy,vz
  double precision :: xav,yav,zav
  type(amr_branch), pointer :: a
  integer :: ixx,iyy,izz,bc_idir,bc_ilr
  !
  ! Do checks
  !
  write(stdo,*) 'ERROR: GPU emulator not yet ready'
  stop
  if(nrfreq.ne.camera_nrfreq) stop 3345
  if(camera_tracemode.ne.1) then
     write(stdo,*) 'ERROR in camera module: for lines only tracemode=1 allowed.'
     stop
  endif
  if(debug_check_all.eq.1) then
     if(rt_incl_lines) then
        if(.not.allocated(gastemp)) then
           write(stdo,*) 'ERROR in line ray tracing: gas temperature not set.'
           stop
        endif
        if(.not.allocated(lines_ray_levpop)) then
           write(stdo,*) 'ERROR in camera_ray1d_raytrace: lines module not ready:'
           write(stdo,*) '  lines_ray_levpop not allocated.'
           stop
        endif
        if(lines_mode.ge.1) then
           if(.not.allocated(lines_levelpop)) then
              write(stdo,*) 'ERROR in camera_ray1d_raytrace: lines module not ready:'
              write(stdo,*) '  lines_levelpop not allocated.'
              stop
           endif
        endif
     endif
     dum = sqrt(dx**2 + dy**2 + dz**2)
     if(abs(dum-1.d0).gt.1d-6) stop 3487
     if(.not.allocated(camera_frequencies)) then
        write(stdo,*) 'ERROR: Wanting to ray-trace using general method, but'
        write(stdo,*) '       camera_frequencies is not allocated.'
        stop
     endif
  endif
  !
  ! Set starting value of celldxmin, i.e. the size of the smallest cell
  ! we will pass through. Note that for cartesian coordinates, since cell 
  ! sizes will then always be cubes of the base size times (1/2)^level
  ! we can use just the deepest level to compute celldxmin.
  !
  ! NOTE: In the AMR module we now changed the level-numbering: Now
  !       the base grid level is level=0 (used to be 1). Hence we must
  !       now set deepestlevel = 0 here, and the multiplication factor
  !       is now (1/2)^level instead of (1/2)^(level-1).
  !
  celldxmin     = 1d99
  deepestlevel  = 0
  !
  ! Set the starting point and the direction
  !
  ray_cart_x    = x
  ray_cart_y    = y
  ray_cart_z    = z
  ray_cart_dirx = dx
  ray_cart_diry = dy
  ray_cart_dirz = dz
  !
  ! Put the distance from the starting point to the observer here
  ! If observer at infinity, simply put distance=1d99
  !
  ray_dsend     = distance 
  !
  ! Check if we start inside or outside the domain
  !
  if(igrid_type.lt.100) then 
     !
     ! We use a regular or AMR grid
     !
     if(igrid_coord.lt.100) then
        !
        ! We use cartesian coordinates
        !
        if(amr_tree_present) then
           !
           ! We use the AMR tree
           !
           call amr_findcell(x,y,z,a)
           if(associated(a)) then
              !
              ! We start inside the domain
              !
              ray_index     = a%leafindex
              ray_indexnext = 0
           else
              !
              ! We start outside the domain, so all indices must be 0
              !
              ray_index     = 0
              ray_indexnext = 0
           endif
        else
           !
           ! We have a regular grid
           !
           call amr_findbasecell(x,y,z,ixx,iyy,izz)
           if(ixx.gt.0) then
              ray_index     = ixx+((iyy-1)+(izz-1)*amr_grid_ny)*amr_grid_nx
              ray_indexnext = 0
           else
              ray_index     = 0
              ray_indexnext = 0
           endif
        endif
        !
     elseif(igrid_coord.lt.200) then
        !
        ! We use spherical coordinates
        !
        write(stdo,*) 'FINDING CELL NOT YET READY FOR SPHERICAL COORDINATES'
        stop
        !
     else
        write(stdo,*) 'ERROR: Cylindrical coordinates not yet implemented'
        stop
     endif
  else
     write(stdo,*) 'SORRY: Delaunay or Voronoi grids not yet implemented'
     stop
  endif
  !
  ! Reset arrays for the 1-D line tracing
  !
  camera_ray_jnu(:,:)   = 0.d0
  camera_ray_alpnu(:,:) = 0.d0
  ray_ns                = 0
  is = 1
  !
  ! Now trace
  !
  arrived = .false.
  do while(.not.arrived)
     !
     ! Check if the ray is not too long
     !
     if(is.gt.ray_nsmax) then
        write(stdo,*) 'ERROR in camera/lines: ray length exceeds maximum.'
        stop
     endif
     !
     ! Back up the current position
     !
     ray_prev_x     = ray_cart_x
     ray_prev_y     = ray_cart_y
     ray_prev_z     = ray_cart_z
     !
     ! Find new position
     !
     if(igrid_type.lt.100) then 
        !
        ! We use a regular or AMR grid
        !
        if(igrid_coord.lt.100) then
           !
           ! We use cartesian coordinates
           !
           call amrray_find_next_location_cart(ray_dsend,            &
                ray_cart_x,ray_cart_y,ray_cart_z,                    &
                ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                ray_index,ray_indexnext,ray_ds,arrived,              &
                levelnext=levelnext,                                 &
                skip_ptr=((.not.camera_secondorder).and.sources_cache_active))
           !
           ! Check if this cell is the smallest so far
           !
           deepestlevel = max(deepestlevel,levelnext)
           !
           ! If we went through one of the boundaries of the
           ! domain, we might need to implement the thermal
           ! boundary, if present
           !
           if(incl_thermbc.ne.0) then
              if((ray_index.eq.0).and.(ray_indexnext.ne.0)) then
                 !
                 ! First determine which boundary we just went
                 ! through 
                 !
                 if(amrray_icross.ge.0) stop 3902  ! Self-consistency check
                 if(amrray_icross.eq.-1) then
                    bc_idir = 1
                    bc_ilr  = 1
                 elseif(amrray_icross.eq.-2) then
                    bc_idir = 1
                    bc_ilr  = 2
                 elseif(amrray_icross.eq.-3) then
                    bc_idir = 2
                    bc_ilr  = 1
                 elseif(amrray_icross.eq.-4) then
                    bc_idir = 2
                    bc_ilr  = 2
                 elseif(amrray_icross.eq.-5) then
                    bc_idir = 3
                    bc_ilr  = 1
                 elseif(amrray_icross.eq.-6) then
                    bc_idir = 3
                    bc_ilr  = 2
                 else
                    stop 4944
                 endif
                 !
                 ! Now set the intensity to the thermal
                 ! emission of the boundary, if the
                 ! thermal boundary is switched on
                 !
                 if(thermal_bc_active(bc_ilr,bc_idir)) then
                    do inu=1,camera_nrfreq
                       intensity(inu) = bplanck(thermal_bc_temp(bc_ilr,bc_idir), &
                                                camera_frequencies(inu))
                    enddo
                 endif
              endif
           endif
           !
        elseif(igrid_coord.lt.200) then
           !
           ! We use spherical coordinates
           !
           call amrray_find_next_location_spher(ray_dsend,           &
                ray_cart_x,ray_cart_y,ray_cart_z,                    &
                ray_cart_dirx,ray_cart_diry,ray_cart_dirz,           &
                ray_index,ray_indexnext,ray_ds,arrived)
           !
           ! Check if this cell is the smallest so far
           !
           ! **** NOT YET READY. Use the camera_amr_zoomfact array
           ! **** multiplied by the local radius to get the correct
           ! **** celldxmin
           write(stdo,*) 'FINDING CELLDXMIN NOT YET READY FOR SPHERICAL COORDINATES'
           stop
           !
        else
           write(stdo,*) 'ERROR: Cylindrical coordinates not yet implemented'
           stop
        endif
        !
        ! Set the camera_istar, which is used for treating finite-size
        ! stars (instead of point source stars)
        !
        camera_istar = amrray_ispherehit
        !   
     else
        write(stdo,*) 'SORRY: Delaunay or Voronoi grids not yet implemented'
        stop
     endif
     !
     ! Check if we are in a cell or not
     !
     if(debug_check_all.eq.1) then
        if(ray_index.gt.nrcellsmax) stop 6271
     endif
     if(ray_index.ge.1) then
        !
        ! Set the length 
        !
        ray_ds            = sqrt( (ray_cart_x-ray_prev_x)**2 + (ray_cart_y-ray_prev_y)**2 + (ray_cart_z-ray_prev_z)**2 )
        camera_ray_ds(is) = ray_ds
        !
        ! Set the dust quantities
        !
        if(rt_incl_dust) then
           if(allocated(dustdens)) then
              sources_dustdens(:) = dustdens(:,ray_index)
              sources_dusttemp(:) = dusttemp(:,ray_index)
           else
              sources_dustdens(:) = 0.d0
              sources_dusttemp(:) = 0.d0
           endif
        endif
        !
        ! Find the local dust j_nu and alpha_nu
        !
        !  ############# FUTURE: ADD SCATTERING ALPHA AND SOURCE AS WELL ###########
        !
        if(rt_incl_dust) then
           temp    = 100.d0     ! Arbitrary temperature...
           do inu=1,camera_nrfreq
              freq  = camera_frequencies(inu)
              alpnu = 0.d0
              jnu   = 0.d0
              do ispec=1,dust_nr_species
                 alpha_a = sources_dustdens(ispec) * find_dust_kappa_interpol(freq,ispec,temp,1,0,0)
                 !      alpha_s = sources_dustdens(ispec) * find_dust_kappa_interpol(freq,ispec,temp,0,1,0)
                 alpnu   = alpnu + alpha_a ! + alpha_s
                 jnu     = jnu + alpha_a * bplanck(sources_dusttemp(ispec),camera_frequencies(inu))
              enddo
              camera_ray_jnu(inu,is)   = jnu
              camera_ray_alpnu(inu,is) = alpnu
           enddo
        else
           camera_ray_jnu(:,is)     = 0.d0
           camera_ray_alpnu(:,is) = 0.d0
        endif
        !
        ! Find the local line j_nu and alpha_nu
        !
        if(rt_incl_lines) then
           !
           ! Set the doppler shift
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
           lines_ray_doppler(is) = dummy / cc
           !
           ! Set the gas temperature
           !
           lines_ray_temp(is)    = gastemp(ray_index)
           !
           ! Set the microturbulence
           !
           if(allocated(lines_microturb)) then
              lines_ray_turb(is) = lines_microturb(ray_index)
           else
              lines_ray_turb(is) = 0.d0
           endif
           !
           ! Set the level populations
           !
           ! NOTE: THE STUFF BELOW IS STILL NOT UP TO DATE
           !
           if(lines_mode.ge.1) then
              !
              ! We use the level populations from the global array
              ! **** THE LINE BELOW IS WRONG ****
              lines_ray_levpop(:,:,is) = lines_levelpop(:,:,ray_index)
           else
              !
              ! We compute the level populations on-the-fly
              !
              do ispec=1,lines_nr_species
                 call lines_compute_ltepop_subset(lines_nrlevels(ispec),    &
                        active_nrlevels(ispec),                             &
                        active_levels(:,ispec),                             &
                        ispec,lines_ray_temp(is),                           &
                        gas_chemspec_numberdens(ispec,ray_index),           &
                        lines_ray_levpop(:,ispec,is))
              enddo
           endif
           !
        endif
     else
        !
        ! Reset all to zero
        !
        ray_ds                = 0.d0
        camera_ray_ds(is)     = 0.d0
        if(rt_incl_lines) then
           lines_ray_doppler(is) = 0.d0
           lines_ray_temp(is)    = 0.d0
           lines_ray_turb(is)    = 0.d0
           lines_ray_levpop(:,:,is) = 0.d0
        endif
        !
     endif
     !
     ! Increase is
     !
     is = is + 1
     !
     ! Decrease ray_dsend
     !
     ray_dsend = ray_dsend - ray_ds
     !
     ! Now make next cell the current cell
     !
     ray_index = ray_indexnext
     !
     ! Do the same for the pointers.
     ! This is grid type dependent.
     !
     if(igrid_type.lt.100) then
        !
        ! AMR type grid
        !
        if(ray_index.gt.0) then
           !
           ! We are in a cell
           !
           if(amr_tree_present) then
              if(.not.((igrid_coord.lt.100).and.amrray_leaf_flat_ready.and.(.not.camera_secondorder).and.sources_cache_active)) then
                 if(associated(amrray_nextcell)) then
                    amrray_cell => amrray_nextcell
                 else
                    amrray_cell => amr_index_to_leaf(ray_index)%link
                 endif
              endif
           else
              if(amrray_ix_next.gt.0) then
                 amrray_ix_curr = amrray_ix_next
                 amrray_iy_curr = amrray_iy_next
                 amrray_iz_curr = amrray_iz_next
              else
                 call amr_regular_get_ixyz(ray_index,amrray_ix_curr,amrray_iy_curr,amrray_iz_curr)
              endif
           endif
        else
           nullify(amrray_cell)
           amrray_ix_curr = -1
           amrray_iy_curr = -1
           amrray_iz_curr = -1
        endif
     else
        write(stdo,*) 'ERROR: This grid type not yet implemented'
        stop
     endif
     !
  enddo
  !
  ! Set the length of the 1-D ray
  !
  ray_ns = is - 1
  !
  ! Return the smallest cell size we encountered
  !
  if(igrid_type.lt.100) then 
     if(igrid_coord.lt.100) then
        celldxmin = (amr_grid_xi(2,1)-amr_grid_xi(1,1)) / (2**deepestlevel)
     elseif(igrid_coord.lt.200) then
        write(stdo,*) 'For spherical coordinates, the celldxmin not yet ready'
        stop
     else
        write(stdo,*) 'ERROR: Cylindrical coordinates not yet implemented'
        stop
     endif
  else
     write(stdo,*) 'SORRY: Delaunay or Voronoi grids not yet implemented'
     stop
  endif
  !
  ! Now install the line sources in the 1-D ray
  !
  if(rt_incl_lines) then
!!!     call lines_addto_jnu_alpnu()
     stop 3333
  endif
  !
  ! Now call the ray tracer of the lines module
  !
  intensity(:) = 0.d0
  !
  ! Do a loop over frequencies
  !
  ! ############## FUTURE: FOR NVIDIA GRAPHICS CARD: PARALLELIZE IN NU HERE #########
  !
  do inu=1,camera_nrfreq
     !
     ! Loop along the ray
     !
     do is=1,ray_ns
        !
        ! Each segment is assumed to be at constant j_nu and alpha_nu.
        !
        ! ############ FUTURE: HERE WE MUST CATCH THIN-LINE DOPPLER 'QUANTUM LEAPS' ############
        !
        expt   = exp(-camera_ray_ds(is)*camera_ray_alpnu(inu,is))
        src    = camera_ray_jnu(inu,is)/camera_ray_alpnu(inu,is)
        intensity(inu) = intensity(inu) * expt + (1.d0-expt) * src
     enddo
  enddo
  !
  ! Done
  !
end subroutine camera_ray1d_raytrace



!----------------------------------------------------------------------------
!                SET THE FREQUENCIES FOR THE CAMERA
!----------------------------------------------------------------------------
subroutine set_camera_frequencies(nfr,freq1,freq2)
  implicit none
  logical :: flag
  integer :: inu,ierr,i,iformat
  integer, intent(in), optional :: nfr
  double precision, intent(in), optional :: freq1,freq2
  logical :: fex1,fex2,gotit
  !
  ! Do some checks
  !
  if((lines_user_widthkms.gt.0.d0).or.(lines_user_iline.gt.0)) then
     !
     ! Apparently the user wants to make a spectral line spectrum
     !
     ! Check that at least both widthkms and iline are set
     !
     if((lines_user_widthkms.le.0).and.(lines_user_nrfreq.gt.1)) then
        write(stdo,*) 'ERROR: If you specify iline, you must also specify widthkms'
        write(stdo,*) '       (unless you make a single wavelength image).'
        write(stdo,*) '       Currently nr of freq = ',lines_user_nrfreq
        stop
     endif
     if(lines_user_iline.le.0) then
        write(stdo,*) 'ERROR: If you specify widthkms, you must also specify iline'
        stop
     endif
     !
     ! Some things can be defaults, if they are not yet set
     ! 
     if(lines_user_ispec.le.0) then
        lines_user_ispec = 1
        if(lines_nr_species.gt.1) then
           write(stdo,*) 'For line spectra we, by default, choose molecular species 1.'
           write(stdo,*) '   Specify with imolspec on the command line if you want another molecule.'
        endif
     endif
     if(lines_user_nrfreq.le.0) then
        lines_user_nrfreq = 100
        write(stdo,*) 'For line spectra we, by default, take nr of frequencies to 100.'
        write(stdo,*) '   Specify with linenlam or linenfreq if you want another nr.'
     endif
  endif
  !
  ! Deallocate frequencies
  !
  if(allocated(camera_frequencies)) deallocate(camera_frequencies)
  !
  ! Check whether to use the above nfr, freq1 and freq2 to make the
  ! frequencies
  !
  if(present(nfr)) then
     !
     ! A regularly spaced grid between freq1 and freq2
     !
     if((.not.present(freq1)).or.(.not.present(freq2))) then
        write(stdo,*) 'ERROR in set_camera_frequencies: either set all or no optional args.'
        stop
     endif
     camera_nrfreq = nfr
     allocate(camera_frequencies(camera_nrfreq),STAT=ierr)
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR in lines module: Could not allocate '
        write(stdo,*) '      camera_frequencies(:).'
        stop 
     endif
     if(camera_nrfreq.gt.1) then
        do inu=1,camera_nrfreq
           camera_frequencies(inu) = freq1 * (freq2/freq1)**   &
                ((inu-1.d0)/(camera_nrfreq-1.d0))
        enddo
     else
        camera_frequencies(1) = freq1
     endif
  else
     !
     ! Now make decisions where to get our frequency grid from
     !
     gotit = .false.
     if((camera_lambdamic.gt.0.d0).and.(camera_lambdamic1.gt.0.d0).and. &
          (camera_range_nlam.gt.1)) then
        if(gotit) then
           write(stdo,*) 'ERROR: You try to use two methods for setting the camera wavelengths.'
           stop
        endif
        !
        ! Make a simple regular grid between lambdamic and lambdamic1
        ! using logarithmic spacing
        !
        camera_nrfreq = camera_range_nlam
        allocate(camera_frequencies(camera_nrfreq),STAT=ierr)
        if(ierr.ne.0) then
           write(stdo,*) 'ERROR in camera module: Could not allocate '
           write(stdo,*) '      camera_frequencies(:).'
           stop 
        endif
        do inu=1,camera_nrfreq
           camera_frequencies(inu) = 1d4*cc / ( camera_lambdamic *   &
                (camera_lambdamic1/camera_lambdamic)**               &
                ((inu-1.d0)/(camera_nrfreq-1.d0)) )
        enddo
        gotit = .true.
        !
     endif
     if((camera_lambdamic.gt.0.d0).and.(.not.gotit)) then
        !
        ! Use exactly this wavelength, given on the command line
        !
        camera_nrfreq = 1
        allocate(camera_frequencies(camera_nrfreq),STAT=ierr)
        if(ierr.ne.0) then
           write(stdo,*) 'ERROR in camera module: Could not allocate '
           write(stdo,*) '      camera_frequencies(:).'
           stop 
        endif
        camera_frequencies(1) = 1d4*cc/camera_lambdamic
        gotit = .true.
        !
     endif
     if(camera_theinu.gt.0) then
        if(gotit) then
           write(stdo,*) 'ERROR: You try to use two methods for setting the camera wavelengths.'
           stop
        endif
        !
        ! Use one of the global frequency array frequencies, selected
        ! on the command line
        !
        if(.not.allocated(freq_nu)) stop
        camera_nrfreq = 1
        allocate(camera_frequencies(camera_nrfreq),STAT=ierr)
        if(ierr.ne.0) then
           write(stdo,*) 'ERROR in camera module: Could not allocate '
           write(stdo,*) '      camera_frequencies(:).'
           stop 
        endif
        camera_frequencies(1) = freq_nu(camera_theinu)
        gotit = .true.
        !
     endif
     if((lines_user_nrfreq.ge.1).and. &
        (lines_user_ispec.gt.0).and.(lines_user_iline.gt.0).and.        &
        rt_incl_lines) then
        if(gotit) then
           write(stdo,*) 'ERROR: You try to use two methods for setting the camera wavelengths.'
           stop
        endif
        !
        ! Use the line user-parameters to set the frequency grid 
        !
        ! Make sure the line data is read, otherwise we cannot specify
        ! the frequencies based on the line positions. 
        !
        call read_lines_all(1)
        !
        ! Check stuff
        !
        if(.not.allocated(lines_nu0)) then
           write(stdo,*) 'ERROR in camera module: while creating line frequencies array'
           write(stdo,*) 'line module not yet initialized.'
           stop
        endif
        if(lines_user_ispec.gt.lines_nr_species) then
           write(stdo,*) 'ERROR in line module: lines_user_ispec out of range'
           stop
        endif
        if(lines_user_iline.gt.lines_nrlines(lines_user_ispec)) then
           write(stdo,*) 'ERROR in line module: lines_user_iline out of range'
           stop
        endif
        !
        ! Allocate the camera frequencies array
        !
        camera_nrfreq = lines_user_nrfreq
        allocate(camera_frequencies(camera_nrfreq),STAT=ierr)
        if(ierr.ne.0) then
           write(stdo,*) 'ERROR in lines module: Could not allocate '
           write(stdo,*) '      camera_frequencies(:).'
           stop 
        endif
        !
        ! Make a window around a particular line
        !
        ! * CONVENTION * : Positive velocity = reddening (moving away from obs)
        !
        if(camera_nrfreq.gt.1) then
           do inu=1,camera_nrfreq
              camera_frequencies(inu) = lines_nu0(lines_user_iline,lines_user_ispec) *  &
                   (1.d0 - lines_user_kms0*1d5/cc -                                     &
                    (2*(inu-1.d0)/(lines_user_nrfreq-1.d0)-1.d0)*                       &
                    lines_user_widthkms*1d5/cc)
           enddo
        else
           camera_frequencies(1) = lines_nu0(lines_user_iline,lines_user_ispec) * &
                (1.d0-lines_user_kms0*1d5/cc)
        endif
        gotit = .true.
     endif
     if(camera_loadlambdas) then
        if(gotit) then
           write(stdo,*) 'ERROR: You try to use two methods for setting the camera wavelengths.'
           stop
        endif
        !
        ! Read frequencies / wavelengths from a file
        !
        inquire(file='camera_frequency.inp',exist=fex1)
        inquire(file='camera_wavelength_micron.inp',exist=fex2)
        if(fex1.and.fex2) then
           write(stdo,*) 'ERROR in camera module: found camera_frequency.inp AND camera_wavelength_micron.inp'
           stop
        endif
        if(fex1) then
           open(unit=1,file='camera_frequency.inp')
           read(1,*) camera_nrfreq
           allocate(camera_frequencies(camera_nrfreq),STAT=ierr)
           if(ierr.ne.0) then
              write(stdo,*) 'ERROR in camera module: Could not allocate '
              write(stdo,*) '      camera_frequencies(:).'
              stop 
           endif
           do inu=1,camera_nrfreq
              read(1,*) camera_frequencies(inu)
           enddo
           close(1)
        elseif(fex2) then
           open(unit=1,file='camera_wavelength_micron.inp')
           read(1,*) camera_nrfreq
           allocate(camera_frequencies(camera_nrfreq),STAT=ierr)
           if(ierr.ne.0) then
              write(stdo,*) 'ERROR in camera module: Could not allocate '
              write(stdo,*) '      camera_frequencies(:).'
              stop 
           endif
           do inu=1,camera_nrfreq
              read(1,*) camera_frequencies(inu)
              camera_frequencies(inu) = 1d4*cc/camera_frequencies(inu)
           enddo
           close(1)
        else
           write(stdo,*) 'ERROR: Cannot find camera_wavelength_micron.inp or'
           write(stdo,*) '       camera_frequency.inp file.'
           stop
        endif
        gotit = .true.
     endif
     if(camera_loadcolor) then
        if(gotit) then
           write(stdo,*) 'ERROR: You try to use two methods for setting the camera wavelengths.'
           stop
        endif
        !
        ! Use a subset of wavelengths from the global frequency array
        !
        if(.not.allocated(freq_nu)) stop
        if(rt_incl_lines) then
           write(stdo,*) 'ERROR: Cannot use SED colors and do lines at the same time'
           stop
        endif
        if(camera_theinu.ge.1) then
           write(stdo,*) 'ERROR: Cannot use SED colors and specify a single frequency at the same time'
           stop
        endif
        inquire(file='color_inus.inp',exist=fex1)
        if(.not.fex1) then
           write(stdo,*) 'ERROR: Could not find file color_inus.inp'
           stop
        endif
        write(stdo,*) 'Reading color_inus.inp file...'
        call flush(stdo)
        open(unit=1,file='color_inus.inp')
        read(1,*) iformat
        read(1,*) camera_nrfreq
        if(camera_nrfreq.le.0) then
           write(stdo,*) 'ERROR: File color_inus.inp corrupt.'
           stop
        endif
        allocate(camera_frequencies(1:camera_nrfreq),STAT=ierr)
        if(ierr.ne.0) then
           write(stdo,*) 'ERROR: Could not allocate camera_frequencies array'
           stop
        endif
        do i=1,camera_nrfreq
           read(1,*) inu
           if((inu.lt.1).or.(inu.gt.freq_nr)) then
              write(stdo,*) 'ERROR: in color_inus.inp inu out of range.'
              stop
           endif
           camera_frequencies(i) = freq_nu(inu)
        enddo
        close(1)
        gotit = .true.
     endif
     if(camera_setfreq_global) then
        if(gotit) then
           write(stdo,*) 'ERROR: You try to use two methods for setting the camera wavelengths.'
           stop
        endif
        !
        ! Use the global frequency array
        !
        if(.not.allocated(freq_nu)) stop
        camera_nrfreq = freq_nr
        allocate(camera_frequencies(1:camera_nrfreq),STAT=ierr)
        if(ierr.ne.0) then
           write(stdo,*) 'ERROR: Could not allocate camera_frequencies array'
           stop
        endif
        do inu=1,camera_nrfreq
           camera_frequencies(inu) = freq_nu(inu)
        enddo
        gotit = .true.
     endif
     if(.not.gotit) then
        write(stdo,*) 'ERROR: No method specified for determining the wavelength grid'
        write(stdo,*) '       of the camera module. Use, on the command line, one of the following:'
        write(stdo,*) '          inu or ilambda followed by an integer'
        write(stdo,*) '          nuhz or lambda followed by a number'
        write(stdo,*) '          color or loadcolor to let RADMC-3D read color_inus.inp'
        write(stdo,*) '          loadlambda to let RADMC-3D read camera_wavelength_micron.inp'
        write(stdo,*) '          globalfreq or globallam to use the global wavelength array.'
        stop
     endif
  endif
end subroutine set_camera_frequencies


!==========================================================================
!             SOME BACKWARD COMPATIBILITY ROUTINES WITH RADMC
!==========================================================================

!--------------------------------------------------------------------------
!                  SET UP PIXEL POSITIONS FOR CIRCULAR IMAGES
!
! Since we now have better methods than the circular images, we do not
! really need these. But since RADMC uses them, and since we want to 
! be able to reproduce old RADMC results with RADMC-3D, it might be useful.
! Note that it only works for spherical coordinates.
!--------------------------------------------------------------------------
subroutine setup_pixels_circular(irmin,irmax,nrphiinf,nrext,dbdr,imethod,nrref)
  use amr_module
  implicit none
  integer :: irmin,irmax,nrphiinf,nrext,dbdr
  integer :: imethod,nrref
  integer :: ix,ir,iins,i,iphi
  integer :: iradius,nrrextra
  doubleprecision :: epsrrr,refdum1,refdum2,telesc_eps,dr
  parameter(telesc_eps=1d-10)
  parameter(epsrrr=1.0d3*telesc_eps)
  !
  ! Check if we are indeed in spherical coordinates
  !
  if(amrray_icoord.ne.1) then 
     write(stdo,*) 'ERROR: You can only use the circular images if you'
     write(stdo,*) '       use spherical coordinates.'
     stop
  endif
  if(.not.allocated(star_r)) then
     write(stdo,*) 'ERROR in circular image generator: For circular images at '
     write(stdo,*) '      a central star is required (even if its luminosity is 0).'
     stop
  endif
  !
  ! Check or fix the central star
  !
  if(nstars.ge.1) then
     !
     ! Set the position of the central star 
     !
     if((abs(star_pos(1,1)).gt.1.d-6*amr_grid_xi(1,1)).or.&
        (abs(star_pos(2,1)).gt.1.d-6*amr_grid_xi(1,1)).or.&
        (abs(star_pos(3,1)).gt.1.d-6*amr_grid_xi(1,1))) then
        write(stdo,*) 'Note: Setting position of first star to (0,0,0).'
     endif
     star_pos(:,1) = 0.d0
  endif
  !
  ! Default
  !
  nrrextra = nrext
  if(nrrextra.lt.0) nrrextra = -nrrextra
  !
  ! Decide on which way the radial rays are arranged
  !     
  if(imethod.eq.0) then
     !
     ! The original method from RADICAL
     !
     if(nrext.gt.0) then
        nrrextra = nrext
        imethod = -1
     elseif(nrext.lt.0) then
        nrrextra = -nrext
        imethod = -2
     else
        write(*,*) 'ERROR: Must have non-zero nrrextra'
        stop
     endif
  endif
  !
  ! Allocate arrays
  !
  cim_nr  = (irmax-irmin+1)*dbdr+nrrextra+nrref
  cim_np  = nrphiinf
  if(allocated(cim_rc)) deallocate(cim_rc)
  if(allocated(cim_ri)) deallocate(cim_ri)
  if(allocated(cim_pc)) deallocate(cim_pc)
  if(allocated(cim_pi)) deallocate(cim_pi)
  if(allocated(cim_surfarea)) deallocate(cim_surfarea)
  allocate(cim_rc(0:cim_nr),cim_ri(0:cim_nr+1))  ! Note: cell 0 = star
  allocate(cim_pc(1:cim_np),cim_pi(1:cim_np+1))
  allocate(cim_surfarea(0:cim_nr,1:cim_np))
  !
  ! Do some checks
  !
  if(irmax.le.irmin) then
     write(stdo,*) 'ERROR Telescope: irmax.le.irmin'
     stop
  endif
  if((nrrextra.gt.0).and.(irmin.ne.1)) then
     write(stdo,*) 'ERROR: In setup_pixels_circular():'
     write(stdo,*) '       In You request extra rays at the ', &
          'inner edge while you dont have irmin=1.'
     write(stdo,*) '       This is contradictory. Aborting...'
     stop
  endif
  if(nstars.ne.1) then
     write(stdo,*) 'ERROR: In circular images: must have nstar==1.'
     stop
  endif
  !
  ! Now let us make the set of rays for the image at
  ! infinity... This consists of a series of concentric rings
  ! of pixels around the center of the object. Each pixel of 
  ! the image corresponds to one ray defined here. This
  ! circular image has coordinates r (in [cm], is the radius
  ! of each ringin the circular image) and phi (in [rad], is
  ! the angle along each concentric ring). 
  !
  ! First make the phi grid, which is the easiest
  !
  do i=1,cim_np
     cim_pc(i) = twopi * (i-0.5d0)/cim_np
  enddo
  do i=1,cim_np+1
     cim_pi(i) = twopi * (i-1.d0)/cim_np
  enddo
  !
  ! Now make the r-grid, which must be adapted to the r-grid of the
  ! model itself. NOTE: It will only adapt itself to the REGULAR radial
  ! grid, not to the AMR grid. 
  !
  ! The 0th pixel is the star
  !
  ir              = 1
  iradius         = 0
  cim_ri(0)       = 0.d0
  cim_rc(0)       = 0.d0
  if(nstars.ge.1) then
     cim_ri(1)    = star_r(1)
  else
     cim_ri(1)    = 0.d0
  endif
  !     
  ! Next make the extra rays, which are the rays with impact parametes
  ! smaller than the radius of the inner edge of the (R,Theta) spatial
  ! grid of the object itself. 
  !
  ir              = 2
  iradius         = 1
  !
  ! These are the original RADICAL-style ways to arrange these
  ! rays. But be careful that there are drawbacks for near-face-on
  ! spectra for very optically thick disks with vertical inner walls.
  !
  if(imethod.eq.-2) then 
     !
     ! The old RADICAL way
     !      
     do ix=1,nrrextra 
        if(iradius.gt.cim_nr) then
           write(stdo,*) 'EROR in circular images: exceeded cim_nr'
           stop
        endif
        if(amr_grid_xi(1,1).le.cim_ri(1)) then
           write(stdo,*) 'ERROR in circular images: Grid inner edge is not'
           write(stdo,*) '      larger than stellar radius.'
           stop
        endif
        cim_rc(iradius) = ( ix * ( amr_grid_xi(1,1) - &
                          cim_ri(1) ) / (nrrextra+1.d0) ) + cim_ri(1)
        iradius = iradius + 1
     enddo
  elseif(imethod.eq.1) then
     !
     ! The newer (RAYTRACE) methods for arranging the rays.
     ! The idea here is to make sure that the inner edge is better
     ! sampled. Also, at some point, I want to introduce here the
     ! method that allows the star to be sampled in a better way,
     ! in case the inner edge of the disk/envelope is not so far 
     ! away from the stellar surface.
     !
     if(nrref.le.0) then
        write(stdo,*) 'ERROR: If new method for ray-arrangement'
        write(stdo,*) '  is chosen, then nrref must be set>0, too'
        stop
     endif
     refdum1 = 0.5d0
     refdum2 = 0.d0
     do ix=1,nrrextra+nrref 
        if(iradius.gt.cim_nr) then
           write(stdo,*) 'BUG in setup_pixels_circular()'
           write(stdo,*) '    iradius exceeds max.'
           stop 155
        endif
        !
        ! A method by which a minimal grid fineness is guaranteed,
        ! but also refinement near the inner edge is done.
        ! 
        if(amr_grid_xi(1,1).le.cim_ri(1)) then
           write(stdo,*) 'ERROR in circular images: Grid inner edge is not'
           write(stdo,*) '      larger than stellar radius.'
           stop
        endif
        if(ix.le.nrrextra) then
           cim_rc(iradius) = ( ix * ( amr_grid_xi(1,1) - &
                             cim_ri(1) ) / (nrrextra+1.d0) ) + cim_ri(1)
        else
           refdum2 = refdum2 + refdum1
           refdum1 = refdum1/2
           cim_rc(iradius) = ( ( nrrextra + refdum2 )            &
                             * ( amr_grid_xi(1,1) - cim_ri(1) ) /    &
                             (nrrextra+1.d0) ) + cim_ri(1)
        endif
        iradius = iradius + 1
     enddo
  else
     stop 33720
  endif
  !
  ! Now make the usual rays, which are the rays with impact parameters
  ! larger than the inner edge, but smaller than the outer edge of the
  ! spatial object. These rays will contain most of the information of 
  ! the image, once the telescope imaging routine has done it's job.
  !
  ! irmax = max(irmax,amr_grid_nx)   ! Bugfix 20.03.2017
  irmax = min(irmax,amr_grid_nx)
  if(irmax.eq.0) irmax=amr_grid_nx   ! 0 means: till the end of the grid
  do ix=irmin,irmax-1
     if(iradius.gt.cim_nr) then
        write(stdo,*) 'BUG setup_pixels_circular(): exceed limits'
        stop 155
     endif
     cim_rc(iradius) = amr_grid_xi(ix,1) * (1.d0 + epsrrr )
     iradius = iradius + 1
     !
     ! If I am not at the last point, and if the dbdr
     ! gt 1 then I will add a few points in between this
     ! R_i and R_i+1.... And I will simply count the amount
     ! of added points....
     !
     if((ix.lt.irmax).and.(dbdr.gt.1)) then
        dr = ( amr_grid_xi(ix+1,1) - amr_grid_xi(ix,1) ) / &
             ( 1.d0*dbdr )
        do iins = 1,dbdr-1
           if(iradius.gt.cim_nr) then
              write(stdo,*) 'BUG in circular images: exceeded limit.'
              stop 155
           endif
           cim_rc(iradius) = amr_grid_xi(ix,1) + iins*dr
           iradius = iradius + 1
        enddo
     endif
  enddo
  if(iradius-1.gt.cim_nr) stop 4
  cim_nr  = iradius - 1
  !
  ! Compute the pixel cell walls 
  !
  do ix=2,cim_nr
     cim_ri(ix) = 0.5d0*(cim_rc(ix)+cim_rc(ix-1))
  enddo
  if(cim_ri(1).ge.cim_rc(1)) stop 4091
  cim_ri(cim_nr+1) = 2*cim_ri(cim_nr) - cim_ri(cim_nr-1) 
  !
  ! Set some auxiliary stuff
  !
  camera_image_halfsize_x = cim_ri(cim_nr+1)
  camera_image_halfsize_y = cim_ri(cim_nr+1)
  camera_image_nx = 0
  camera_image_ny = 0
  camera_image_nr   = cim_nr
  camera_image_nphi = cim_np
  !
  ! Calculate the surface areas of these "pixels"
  !
  do ir=0,camera_image_nr
     do iphi=1,camera_image_nphi
        cim_surfarea(ir,iphi) = 0.5d0 * ( cim_ri(ir+1)**2 - cim_ri(ir)**2 ) * &
             ( cim_pi(iphi+1) - cim_pi(iphi) )
     enddo
  enddo
  !
end subroutine setup_pixels_circular

!-------------------------------------------------------------------------
!                         MAKE A CIRCULAR IMAGE
! 
! In parcicular for models in spherical coordinates it can be useful to
! arrange the pixels not in x and y, but instead in r and phi. This allows
! one to automatically adapt to the refining grid toward the origin. It
! also makes it easier to analyze the results of 1-D models, because you
! will then merely get intensity as a function of radius instead of the
! overkill of a full x,y image.
!
! The method used for setting up the pixels is the "tangent ray method",
! with several additions. 
!
! DEPENDENCE ON SETTINGS:
!    camera_circ_nrphiinf  The number of pixels arranged in each circle (i.e.
!                          the number of phi-pixels). For 1-D spherically symmetric
!                          models this can be set to 1, because we do not expect 
!                          any differences in the image along the phi-direction 
!                          for spherically symmetric models. Recommended value
!                          for 2-D axisymmetric and 3-D models: something of the
!                          order of 128. 
!    camera_circ_nrext     The number of extra rays inside of the inner edge
!                          between the stellar surface and the grid inner edge.
!                          Recommended value: something like 10.
!    camera_circ_dbdr      For the original tangent-ray method this should be 
!                          set to 1. If set to 2 or higher, then for each radial
!                          coordinate in the spherical coordinates, extra rays
!                          are inserted. For dbdr=2 there will be 2 radial 
!                          pixel circles for each radial coordinate grid point. 
!                          More accurate but substantially slower. Reccomended
!                          value is 1.
!    camera_circ_imethod   Set this to 1 (the other methods are for backward
!                          compatibility with older radiative transfer programs).
!    camera_circ_nrref     Further refinement near inner grid edge. Recommended
!                          value is 1 (no further refinement).
!-------------------------------------------------------------------------
subroutine camera_make_circ_image()
  use amr_module
  implicit none
  double precision :: r,phi,px,py,x,y,z
  integer :: inu,ir,iphi,ierr,inu0,inu1,ierror,ispec
  double precision :: celldxmin,quvsq
  double precision :: dirx,diry,dirz,distance,xbk,ybk,zbk,svcx,svcy,svcz
  logical :: domc
  character*80 :: strint
  integer :: iact,icnt,ilinesub
  logical :: redo
  integer :: irmin,irmax
  !
  ! Set some defaults
  !
  irmin = 1
  irmax = amr_grid_nx
  !
  ! Circular images are only possible if you use spherical coordinates
  !
  if((igrid_coord.lt.100).or.(igrid_coord.ge.200)) then
     write(stdo,*) 'ERROR: Circular images only allowed for spherical coordinates.'
     stop
  endif
  !
  ! Subpixeling not allowed in spherical images
  !
  if(camera_diagnostics_subpix) then
     write(stdo,*) 'ERROR: Subpixeling is not allowed in circular images.'
     stop
  endif
  !
  ! Local observer not allowed in circular images
  !
  if(camera_localobserver) then
     write(stdo,*) 'ERROR: local observer mode not allowed in circular images.'
     stop
  endif
  !
  ! For now we do not allow more than 1 star in the spherical images
  !
  if(nstars.gt.1) then
     write(stdo,*) 'ERROR: In circular images at the moment only one star allowed.'
     stop
  endif
  !
  ! Set up the circular/radial pixel arrangement for the circular image
  ! 
  call setup_pixels_circular(irmin,irmax,                            &
                             camera_circ_nrphiinf,camera_circ_nrext, &
                             camera_circ_dbdr,camera_circ_imethod,   &
                             camera_circ_nrref)
  !
  ! If the dust emission is included, then make sure the dust data,
  ! density and temperature are read. If yes, do not read again.
  !
  if(rt_incl_dust) then
     call read_dustdata(1)
     call read_dust_density(1)
     call read_dust_temperature(1)
     if(alignment_mode.ne.0) then
        call aligned_grains_init(1)
     endif
  endif
  !
  ! If line emission is included, then make sure the line data are
  ! read. If yes, then do not read it again.
  !
  if(rt_incl_lines) then
     call read_lines_all(1)
  endif
  !
  ! Do a check
  !
  if(rt_incl_lines.and.(lines_maxshift.le.0.d0)) then
     write(stdo,*) 'INTERNAL ERROR in lines: lines_maxshift variable not set'
     stop
  endif
  !
  ! If gas continuum is included, then make sure the gas continuum
  ! data are read. If yes, then do not read it again.
  !
  if(rt_incl_gascont) then
     call gascont_init(1)
  endif
  !
  ! If lines are active, and if the level populations are to be calculated
  ! beforehand and stored in the big array, then compute them now, if not
  ! already done. 
  !
  ! Note: it only stores those levels which are selected in the "subset"
  ! (see lines_module.f90). The idea of the subset is that to save memory
  ! you may not want to store all level populations.  Example: A molecule
  ! may have 30 relevant levels. If you need to store all populations
  ! globally, then you need 30 x 8 bytes x nrcells of memory. For large
  ! grids that could be very much. If, however, you wish to only model one
  ! of the lines, then only 2 level populations have to be stored at each
  ! point (the upper and the lower level belonging to that line). If you
  ! select these 2 levels as your "subset" then only these 2 levels will be
  ! stored in the global lines_levelpop() array, saving a lot of memory. For
  ! the LVG method all levels are needed *locally* to compute the
  ! populations, but once these populations are computed, only the 2
  ! relevant ones are then stored in the *global* array lines_levelpop().
  !
  ! You can select this subset manually (in the lines.inp file) or
  ! automatically (by calling the subroutine
  ! lines_automatic_subset_selection() in the lines_module.f90).  The latter
  ! is done just above here.
  !
  if(rt_incl_lines) then
     if((lines_mode.ge.1).and.(lines_mode.le.9)) then
        !
        ! Level subset selection
        !
        if(lines_autosubset) then
           !
           ! If requested, do an automatic subset selection of the
           ! molecular levels
           ! 
           call lines_automatic_subset_selection(camera_nrfreq,     &
                camera_frequencies,1,camera_nrfreq,lines_maxshift,  &
                redo)
           !
           ! Now force a recomputation of the populations, unless
           ! "redo" is .false., meaning that we have the same
           ! levels as before (and thus the population as computed
           ! before must be still correct). Note that if there
           ! exists no lines_levelpop() array, then redo will also
           ! be .true.
           !
           if(redo) then
              iact=2
           else
              iact=1
           endif
           call lines_compute_and_store_local_populations(iact)
        else
           !
           ! Subset is not automatically selected. So either it has
           ! been selected manually or not at all (in which case the
           ! "subset" is the full set of levels).
           !
           write(stdo,*) 'Will store level populations for all levels or ',   &
                'for a manually (in lines.inp) selected subset of levels.'
           !
           ! Now compute the populations only if they have not yet been
           ! computed. If the lines_popul() array is present, we know that
           ! it contains the correct populations, because the subset
           ! is fixed by the user (or is the complete set). 
           !
           call lines_compute_and_store_local_populations(1)
           !
        endif
     endif
  endif
  !
  ! Do the initializing of the camera
  !
  call camera_init()
  !
  ! Warnings
  !
  if(rt_incl_lines.and.(lines_mode.lt.0).and.(scattering_mode.ne.0)) then
     write(stdo,*) 'WARNING: Using dust scattering AND line transfer with '
     write(stdo,*) '         on-the-fly level population determination can'
     write(stdo,*) '         make RADMC-3D very slow, because dust scattering'
     write(stdo,*) '         means that the transfer must be done freq-by-freq,'
     write(stdo,*) '         and thus the populations must be recalculated'
     write(stdo,*) '         at each freq, which is slowing down the code.'
     write(stdo,*) '         Various possible solutions:'
     write(stdo,*) '          1. If possible, switch off dust scattering'
     write(stdo,*) '             (for instance for far-IR or mm wavelengths)'
     write(stdo,*) '             by setting scattering_mode_max=0 in radmc3d.inp'
     write(stdo,*) '          2. Use not-on-the-fly populations (lines_mode>0)'
     write(stdo,*) '             [at the moment this mode is still in prep]'
  endif
  !
  ! Check
  !
  if(camera_nrfreq.lt.1) then
     write(stdo,*) 'ERROR in camera module: camera frequency array'
     write(stdo,*) '      not set when calling camera_make_circ_image()'
     stop
  endif
  !
  ! Pre-compute cosines and sines
  ! For the camera-at-infinity view the angles are given and the
  ! cos and sin can be calculated easily
  !
  camera_pointing_cos_posang  = cos(camera_pointing_degr_posang*pi/180.)
  camera_pointing_sin_posang  = sin(camera_pointing_degr_posang*pi/180.)
  camera_observer_cos_theta   = cos(camera_observer_degr_theta*pi/180.)
  if(igrid_coord.ge.100 .and. igrid_coord.lt.200 .and. abs(camera_observer_degr_theta).eq.90.d0) &
       camera_observer_cos_theta = 0.d0
  camera_observer_sin_theta   = sin(camera_observer_degr_theta*pi/180.)
  camera_observer_cos_phi     = cos(camera_observer_degr_phi*pi/180.)
  camera_observer_sin_phi     = sin(camera_observer_degr_phi*pi/180.)
  !
  ! For now we do not allow multiple vantage points
  !
  if(mcscat_nrdirs.gt.1) then
     write(stdo,*) 'ERROR: Multiple vantage points is not yet allowed in this version!'
     stop
  endif
  !
  ! Check if we need to (re)do the one-frequency scattering Monte Carlo simulation
  !
  domc = .false.
  if(scattering_mode.ge.1) then
     !
     ! For now scattering is not allowed in local observer mode
     !
     if(camera_localobserver) then
        write(stdo,*) 'ERROR: At the moment scattering is not'
        write(stdo,*) '       allowed for local observer mode.'
        stop
     endif
     !
     ! Compute the direction vector of the observer. Start with (0,0,1).
     ! Actually this is only necessary for scattering_mode.ge.2, but alas.
     !
     dirx = 0.d0
     diry = 0.d0
     dirz = 1.d0
     !
     ! A rotation in the y,z plane, i.e. going from pole-on
     ! to more face-on (if a disk is assumed to be present in the x-y plane)
     !
     ybk  = diry
     zbk  = dirz
     diry = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
     dirz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
     !
     ! Then a rotation in the x,y plane, rotating horizontally around
     ! the object. If the camera looks toward the object, then the
     ! camera now moves to the left (clockwise around the object).
     !
     xbk  = dirx
     ybk  = diry
     dirx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
     diry =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
     !
     ! Checks
     !
     if(abs(dirx**2+diry**2+dirz**2-1.d0).gt.1d-6) then
        write(stdo,*) 'ERROR in camera module: direction vector not OK.'
        write(stdo,*) dirx,diry,dirz
        stop
     endif
     !
     ! Compute the S-vector of observer for polarization. Start with (0,1,0).
     ! Actually this is only necessary for scattering_mode.ge.4, but it
     ! never hurts.
     !
     svcx = 0.d0
     svcy = 1.d0
     svcz = 0.d0
     !
     ! Rotate camera along its axis 
     !
     ! Note that the camera is rotated in clockwise direction, so any
     ! image is rotated in counter-clockwise direction on the CCD
     !
     xbk  = svcx
     ybk  = svcy
     svcx = camera_pointing_cos_posang * xbk + camera_pointing_sin_posang * ybk
     svcy =-camera_pointing_sin_posang * xbk + camera_pointing_cos_posang * ybk
     !
     ! Then a rotation in the y,z plane, i.e. going from pole-on
     ! to more face-on (if a disk is assumed to be present in the x-y plane)
     !
     ybk  = svcy
     zbk  = svcz
     svcy = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
     svcz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
     !
     ! Then a rotation in the x,y plane, rotating horizontally around
     ! the object. If the camera looks toward the object, then the
     ! camera now moves to the left (clockwise around the object).
     !
     xbk  = svcx
     ybk  = svcy
     svcx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
     svcy =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
     !
     ! Checks
     !
     if(abs(svcx**2+svcy**2+svcz**2-1.d0).gt.1d-6) then
        write(stdo,*) 'ERROR in camera module: S-vector not OK.'
        write(stdo,*) svcx,svcy,svcz
        stop
     endif
     if(abs(svcx*dirx+svcy*diry+svcz*dirz).gt.1d-6) then
        write(stdo,*) 'INTERNAL ERROR: Somehow the S-vector is not '
        write(stdo,*) '  perpendicular to the direction vector... Warn author.'
        stop
     endif
     !
     ! Some simple tests to see if a new MC calculation is necessary
     !
     if((.not.allocated(mcscat_dirs)).and.(scattering_mode.gt.1)) domc=.true.
     if(allocated(mcscat_dirs).and.(scattering_mode.eq.1)) then
        write(stdo,*) 'ERROR: if isotropic scattering is set, then do not set the mcscat_dirs(:,:) array...'
        stop
     endif
     if(mcscat_nrdirs.ne.1) domc=.true.
     if(.not.camera_scatsrc_allfreq) domc=.true.
     !
     ! Some more subtle tests to see if a new MC calculation is necessary
     !
     if(camera_scatsrc_allfreq) then
        if(mc_nrfreq.ne.camera_nrfreq) then
           domc=.true.
        else
           do inu=1,camera_nrfreq
              if(abs((camera_frequencies(inu)-mc_frequencies(inu))/   &
                     (camera_frequencies(inu)+mc_frequencies(inu))).gt.1d-10) domc=.true.
           enddo
        endif
        if(allocated(mcscat_dirs)) then
           mcscat_current_dir = 1
           if((abs(mcscat_dirs(1,mcscat_current_dir)-dirx).gt.1d-6).or.   &
              (abs(mcscat_dirs(2,mcscat_current_dir)-diry).gt.1d-6).or.   &
              (abs(mcscat_dirs(3,mcscat_current_dir)-dirz).gt.1d-6)) then
              domc=.true.
           endif
        endif
     endif
  endif
  !
  ! Prepare the direction for the scattering source function
  ! For now allow only one single direction (i.e. one single vantage point)
  !
  if(domc.and.(scattering_mode.gt.1)) then
     if((igrid_coord.ge.100).and.(amr_dim.ne.3)) then
        !
        ! Special case: 2D axisymmetric model in spherical coordinate
        ! but with full scattering mode (only possible for scattering_mode.ge.5).
        !
        if(amr_dim.eq.1) then
           write(stdo,*) 'ERROR: scattering_mode.ge.2 is incompatible with'
           write(stdo,*) '       1-D spherical coordinates.'
           stop
        endif
        if(scattering_mode.lt.5) then
           write(stdo,*) 'ERROR: scattering_mode.lt.5 is incompatible with'
           write(stdo,*) '       2-D spherical coordinates.'
           stop
        endif
        if(camera_secondorder) then
           write(stdo,*) 'ERROR: At the moment the 2-D axisymmetric full-scattering mode is not yet'
           write(stdo,*) '       compatible with second order ray-tracing... :-('
           stop
        endif
        !
        ! Switch on the special treatment
        !
        dust_2daniso = .true.
        !
        ! Extend the scattering source array to dust_2daniso_nphi + 1 phi-angle
        ! points starting with phi=0 and ending with phi=360 degrees
        !
        mcscat_nrdirs = dust_2daniso_nphi + 1
        !
        ! Make sure that the ray tracing cannot make larger steps
        ! than a maximum angle wrt the origin. Reason: for near edge-on
        ! views a ray could otherwise pass through a cell (=annulus) 
        ! almost along the annulus tube, and change phi angle too much,
        ! thereby skipping intermediate angles. That is bad for the 
        ! interpolation of the scattering source function.
        !
        if(camera_maxdphi.eq.0.d0) then
           write(stdo,*) 'WARNING: 2-D anisotropic scattering without camera_maxdphi set... Dangerous.'
        endif
        if(camera_maxdphi.gt.twopi/dust_2daniso_nphi) then
           camera_maxdphi = twopi / dust_2daniso_nphi
        endif
        if(camera_maxdphi.ge.0.5d0) camera_maxdphi=0.5d0
        !
        ! Message
        !
        write(stdo,*) 'Note: Using 2-D full-phase scattering mode. This requires a bit of extra memory.'
     else
        !
        ! Normal case (3-D)
        !
        mcscat_nrdirs = 1
     endif
     !
     ! Make the scattering direction the same as the direction of
     ! viewing. 
     ! For now allow only one single direction (i.e. one single vantage point)
     !
     ! NOTE: For 2-D axisymmetric models in spherical coordinates, we
     !       do things in a special way: we reserve mcscat_nrdirs 
     !       "directions", which are in fact all the same, but for
     !       the scattering source function we will set the scattering
     !       event at different positions. 
     !
     if(allocated(mcscat_dirs)) deallocate(mcscat_dirs)
     allocate(mcscat_dirs(1:3,1:mcscat_nrdirs),STAT=ierr)
     if(ierr.gt.0) then
        write(stdo,*) 'ERROR: Could not allocate mcscat_dirs()'
        stop
     endif
     mcscat_current_dir = 1
     mcscat_dirs(1,1:mcscat_nrdirs) = dirx
     mcscat_dirs(2,1:mcscat_nrdirs) = diry
     mcscat_dirs(3,1:mcscat_nrdirs) = dirz
     !
     ! For convenience, store this also here in the camera module
     ! (works only for a single vantage point)
     !
     camera_dir(1) = dirx
     camera_dir(2) = diry
     camera_dir(3) = dirz
     !
     ! In case you want to include polarization, we set also the
     ! S-vectors, which will be perpendicular to the direction 
     ! vector, and pointing vertically upward in the image plane.
     !
     if(allocated(mcscat_svec)) deallocate(mcscat_svec)
     allocate(mcscat_svec(1:3,1:mcscat_nrdirs),STAT=ierr)
     if(ierr.gt.0) then
        write(stdo,*) 'ERROR: Could not allocate mcscat_svec()'
        stop
     endif
     mcscat_svec(1,1:mcscat_nrdirs) = svcx
     mcscat_svec(2,1:mcscat_nrdirs) = svcy
     mcscat_svec(3,1:mcscat_nrdirs) = svcz
     !
     ! For convenience, store this also here in the camera module
     ! (works only for a single vantage point)
     !
     camera_svec(1) = svcx
     camera_svec(2) = svcy
     camera_svec(3) = svcz
     !
     ! But mirror symmetry is not allowed for anisotropic scattering
     !
     if((igrid_coord.ge.100).and.(igrid_coord.le.199)) then
        if(igrid_mirror.ne.0) then
           write(stdo,*) 'ERROR: Mirror symmetry not compatible with anisotropic scattering.'
           stop
        endif
     endif
  endif
  !
  ! Reset flag
  !
  camera_warn_resolution = .false.
  call sources_invalidate_vertex_cache()
  call camera_prep_ray_constants()
  !
  ! Message
  !
  write(stdo,*) 'Rendering circular image(s)...'
  !
  ! Now make the image. We can do so in two different ways. The first is to
  ! do all frequencies (wavelengths) at once. If scattering is included this
  ! requires the precomputing of the scattering source function at all
  ! wavelengths.  This can have a too large memory requirement.  The second
  ! is to do it frequency-by-frequency, and doing a MC calculation for each
  ! of them separately. That saves a lot of computer memory, so it is the
  ! preferred method for large simulations when making spectra. But it may
  ! be slower. The way to choose one or the other is with the switch called
  ! camera_scatsrc_allfreq.
  !
  if(((scattering_mode.eq.0).or.camera_scatsrc_allfreq).and.   &
      (.not.camera_secondorder)) then
     !
     ! Multi-wavelength Method 1:
     !
     ! Do all frequencies at once for each pixel. This is the preferred
     ! method for cases without scattering. With scattering this requires a
     ! lot of memory to store the scattering source function for all
     ! frequencies, so it might not be the best for that.
     !
     ! Note that at present this multi-frequency mode is not available
     ! for second order integration of the transfer equation (i.e. with
     ! the corner points). 
     !
     inu0 = 1
     inu1 = camera_nrfreq
     !
     ! Tell the ray tracer that if scattering is done, then it is done
     ! frequency dispersed
     !
     camera_mcscat_monochromatic = .false.
     !
     ! If necessary, then do the scattering source functions at all
     ! frequencies beforehand.  WARNING: This can be a very large array!
     !
     if(domc) then
        if(allocated(mc_frequencies)) deallocate(mc_frequencies)
        mc_nrfreq=camera_nrfreq
        allocate(mc_frequencies(1:mc_nrfreq),STAT=ierr)
        if(ierr.ne.0) then
           write(stdo,*) 'ERROR: Could not allocate mc_frequencies(:) array'
           stop
        endif
        mc_frequencies(:) = camera_frequencies(:)
        !
        ! Message
        !
        write(stdo,*) 'Doing scattering Monte Carlo simulation...'
        call flush(stdo)
        !
        ! Do Monte Carlo simulation
        !
        if(camera_lambda_starlight_single_scat_mode.eq.0) then
           call do_monte_carlo_scattering(rt_mcparams,ierror,do_resetseed,&
                                          scatsrc=.true.)
           write(stdo,*) 'Average number of scattering events per photon package = ', &
                      ieventcounttot/(1.d0*rt_mcparams%nphot_scat)
           !
           ! If the Monte Carlo settings are very conservative, then give a warning
           ! that you may want to change this (but at your own risk). 
           !
           if(mc_scat_maxtauabs.gt.5.d0) then
              write(stdo,*) 'Tip for speed-up: By default the settings of RADMC-3D are conservative (i.e. safe but slow).'
              write(stdo,*) '   A photon package in monochromatic Monte Carlo is only destroyed after tau_abs = ',mc_scat_maxtauabs
              write(stdo,*) '   In most cases, however, an optical depth limit of 5 is enough.'
              write(stdo,*) '   You can (though at your own risk) speed this up by adding the following line to radmc3d.inp:'
              write(stdo,*) '   mc_scat_maxtauabs = 5.d0'
           endif
        elseif(camera_lambda_starlight_single_scat_mode.eq.1) then
           call do_lambda_starlight_single_scattering(rt_mcparams,ierror,scatsrc=.true.)
        elseif(camera_lambda_starlight_single_scat_mode.eq.2) then
           call do_lambda_starlight_single_scattering_simple(rt_mcparams,ierror,scatsrc=.true.)
        else
           write(stdo,*) 'Lambda single scattering mode cannot be other than 0 or 1 or 2 for now.'
           stop 8762
        endif
     endif
     !
     ! Pre-compute which lines and which levels for line transfer may
     ! contribute to these wavelengths. Note that this only has to be
     ! pre-computed if the serial ray tracing is used, but we do it 
     ! nevertheless, as it will not hurt.
     !
     if(rt_incl_lines) then
        ! ------------------------------------------------------------------
        ! Attila Juhasz
        ! lines_find_active_lines_leves -> if all energy levels are known - leiden
        ! format for line data
        ! lines_find_active_lines_linelist -> for linelist mode
        ! ------------------------------------------------------------------
        !   call lines_find_active_lines_levels(camera_nrfreq,             &
        !                   camera_frequencies,inu0,inu1,lines_maxshift)
        !
        if(lines_maxnrlevels.gt.0) then
           call lines_find_active_lines_levels(camera_nrfreq,             &
                camera_frequencies,inu0,inu1,lines_maxshift)
        else
           call lines_find_active_lines_linelist(camera_nrfreq,             &
                camera_frequencies,inu0,inu1,lines_maxshift)
        endif
        ! ------------------------------------------------------------------
     endif
     !
     ! Message
     !
     if(inu0.eq.inu1) then
        write(stdo,*) 'Ray-tracing image for lambda = ', &
                1d4*cc/camera_frequencies(inu0),' micron...'
     else
        call integer_to_string(abs(inu1-inu0)+1,strint)
        write(stdo,*) 'Ray-tracing images: all '//trim(strint)//' wavelength at once...'
     endif
     !
     ! Now make the image at all wavelengths simultaneously
     !
     call camera_make_circ_image_sub(inu0,inu1)
     !
  else
     !
     ! Multi-wavelength Method 2:
     !
     ! If scattering is included, we need the scattering source function. Since this 
     ! array is easily too big to be stored for all wavelengths: In this method we
     ! compute the scattering source function for each frequency separately, and then
     ! make the corresponding image, and then go to the next frequency.
     !
     ! Tell the ray tracer that if scattering is done, then it is done
     ! one frequency at a time, i.e. the scattering source function is
     ! just one frequency bin.
     !
     camera_mcscat_monochromatic = .true.
     !
     ! Since we recompute the scattering source function for each wavelength, the domc
     ! is by default true. Note that if you make an image at a single wavelength you 
     ! may want to be able to make use of a previously computed source function, if for
     ! instance you make your next image at the same vantage point, the same wavelength
     ! but at a different zoom factor or so. In that case, please set the flag
     ! camera_scatsrc_allfreq to .true.. 
     !
     if(domc) then
        if(allocated(mc_frequencies)) deallocate(mc_frequencies)
        mc_nrfreq=1
        allocate(mc_frequencies(1:1),STAT=ierr)
     endif
     !
     ! Batched multi-wavelength 2nd-order / Doppler-catching fast path
     !
     if(camera_secondorder .and. (camera_nrfreq.gt.1) .and. (.not.camera_localobserver) .and. &
        (.not.domc) .and. (camera_tracemode.eq.1) .and. &
        ((scattering_mode.eq.0).or.camera_scatsrc_allfreq)) then
        block
           integer :: nf_blk, nst_b, i0_blk, inu_f
           integer(kind=8) :: bytes_per_nu
           logical :: cont_is_zero
           cont_is_zero = camera_catch_doppler_line .and. (.not.rt_incl_dust) .and. &
                          (.not.rt_incl_gascont) .and. (.not.rt_incl_userdef_srcalp) .and. &
                          (incl_stellarsrc.eq.0)
           if(cont_is_zero) then
              nf_blk = min(camera_nrfreq, 64)
           else
              nst_b        = merge(4, 1, camera_stokesvector)
              bytes_per_nu = int(max(1, amr_nr_vertices), 8) * int(nst_b + 1, 8) * 8_8
              nf_blk       = max(1, min(camera_nrfreq, int(64000000_8 / max(1_8, bytes_per_nu))))
           endif
           sources_localobserver = .false.
           dirx = 0.d0; diry = 0.d0; dirz = 1.d0
           ybk  = diry; zbk  = dirz
           diry = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
           dirz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
           xbk  = dirx; ybk  = diry
           dirx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
           diry =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
           if(abs(dirx**2+diry**2+dirz**2-1.d0).gt.1d-6) then
              write(stdo,*) 'ERROR in camera module: direction vector not OK.'
              write(stdo,*) dirx,diry,dirz
              stop
           endif
           ray_cart_dirx = dirx
           ray_cart_diry = diry
           ray_cart_dirz = dirz
           !
           do i0_blk=1,camera_nrfreq,nf_blk
              inu0 = i0_blk
              inu1 = min(camera_nrfreq, i0_blk + nf_blk - 1)
              if(rt_incl_lines) then
                 if(lines_maxnrlevels.gt.0) then
                    call lines_find_active_lines_levels(camera_nrfreq, &
                         camera_frequencies,inu0,inu1,lines_maxshift)
                 else
                    call lines_find_active_lines_linelist(camera_nrfreq, &
                         camera_frequencies,inu0,inu1,lines_maxshift)
                 endif
                 if(camera_catch_doppler_line) then
                    if(.not.(sources_vertex_dc_matches_active().and.allocated(sources_vertex_line_nup))) then
                       call sources_invalidate_vertex_cache()
                       if(allocated(sources_vertex_line_nup)) then
                          !$OMP PARALLEL
                          if(allocated(sources_local_line_ndown_curr)) deallocate(sources_local_line_ndown_curr)
                          if(allocated(sources_local_line_nup_curr)) deallocate(sources_local_line_nup_curr)
                          if(allocated(sources_local_line_ndown_prev)) deallocate(sources_local_line_ndown_prev)
                          if(allocated(sources_local_line_nup_prev)) deallocate(sources_local_line_nup_prev)
                          if(allocated(sources_local_line_ndown_end)) deallocate(sources_local_line_ndown_end)
                          if(allocated(sources_local_line_nup_end)) deallocate(sources_local_line_nup_end)
                          !$OMP END PARALLEL
                          deallocate(sources_cell_line_ndown)
                          deallocate(sources_cell_line_nup)
                          deallocate(sources_vertex_line_ndown)
                          deallocate(sources_vertex_line_nup)
                       endif
                       sources_vertex_lines_nractivetot = 0
                       do ispec=1,lines_nr_species
                          sources_vertex_lines_nractivetot = sources_vertex_lines_nractivetot + &
                               active_nrlines(ispec)
                       enddo
                       allocate(sources_vertex_line_nup(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                       allocate(sources_vertex_line_ndown(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                       allocate(sources_cell_line_nup(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                       allocate(sources_cell_line_ndown(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                       !$OMP PARALLEL
                       allocate(sources_local_line_nup_curr(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_ndown_curr(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_nup_prev(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_ndown_prev(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_nup_end(1:sources_vertex_lines_nractivetot))
                       allocate(sources_local_line_ndown_end(1:sources_vertex_lines_nractivetot))
                       !$OMP END PARALLEL
                    endif
                 endif
              endif
              if(inu1.gt.inu0) then
                 call integer_to_string(inu1-inu0+1,strint)
                 write(stdo,*) 'Ray-tracing images: '//trim(strint)//' wavelengths at once (2nd order)...'
                 call sources_compute_snualphanu_at_vertices_multi(inu0,inu1,camera_stokesvector)
                 if(sources_vertex_multi_active) then
                    call camera_make_circ_image_sub(inu0,inu1)
                 else
                    do inu_f=inu0,inu1
                       call sources_compute_snualphanu_at_vertices(inu_f,camera_stokesvector)
                       call camera_make_circ_image_sub(inu_f,inu_f)
                    enddo
                 endif
              else
                 write(stdo,*) 'Ray-tracing image for lambda = ', &
                      1d4*cc/camera_frequencies(inu0),' micron...'
                 call sources_compute_snualphanu_at_vertices(inu0,camera_stokesvector)
                 call camera_make_circ_image_sub(inu0,inu0)
              endif
           enddo
           call sources_clear_vertex_multi()
        end block
     else
     !
     ! Do a loop over all camera frequencies
     !
     do inu0=1,camera_nrfreq
        !
        ! Set this by default
        !
        inu1=inu0
        !
        ! If we must do Monte Carlo, then do this
        !
        if(domc) then
           !
           ! Set the wavelength for the Monte Carlo scattering simulation
           !
           mc_frequencies(1) = camera_frequencies(inu0)
           !
           ! Message
           !
           write(stdo,*) 'Doing scattering Monte Carlo simulation for lambda = ', &
                1d4*cc/mc_frequencies(1),' micron...'
           call flush(stdo)
           !
           ! Call the single wavelength Monte Carlo module
           !
           if(camera_lambda_starlight_single_scat_mode.eq.0) then
              call do_monte_carlo_scattering(rt_mcparams,ierror,do_resetseed,&
                                             scatsrc=.true.)
              write(stdo,*) 'Average number of scattering events per photon package = ', &
                      ieventcounttot/(1.d0*rt_mcparams%nphot_scat)
              !
              ! If the Monte Carlo settings are very conservative, then give a warning
              ! that you may want to change this (but at your own risk). 
              !
              if(mc_scat_maxtauabs.gt.5.d0) then
                 write(stdo,*) 'Tip for speed-up: By default the settings of RADMC-3D are conservative ', &
                      '(i.e. safe but slow).'
                 write(stdo,'(A68,A16,F6.2)') '   A photon package in monochromatic Monte Carlo is only destroyed ', &
                      'after tau_abs = ',mc_scat_maxtauabs
                 write(stdo,*) '   In most cases, however, an optical depth limit of 5 is enough.'
                 write(stdo,*) '   You can (though at your own risk) speed this up by adding the following ', &
                      'line to radmc3d.inp:'
                 write(stdo,*) '   mc_scat_maxtauabs = 5.d0'
              else
                 if(mc_scat_maxtauabs.gt.2.d0) then
                    write(stdo,'(A36,F6.2,A36)') ' Warning: Using mc_scat_maxtauabs = ',mc_scat_maxtauabs, &
                         ' (this is fine, but be aware of it).'
                 else
                    write(stdo,'(A36,F6.2,A34)') ' ERROR: Using mc_scat_maxtauabs = ',mc_scat_maxtauabs, &
                         ': This is too low...'
                 endif
              endif
           elseif(camera_lambda_starlight_single_scat_mode.eq.1) then
              call do_lambda_starlight_single_scattering(rt_mcparams,ierror,scatsrc=.true.)
           elseif(camera_lambda_starlight_single_scat_mode.eq.2) then
              call do_lambda_starlight_single_scattering_simple(rt_mcparams,ierror,scatsrc=.true.)
           else
              write(stdo,*) 'Lambda single scattering mode cannot be other than 0 or 1 or 2 for now.'
              stop 8762
           endif
        endif
        !
        ! Pre-compute which lines and which levels for line transfer may
        ! contribute to these wavelengths. Note that this only has to be
        ! pre-computed if the serial ray tracing is used, but we do it 
        ! nevertheless, as it will not hurt.
        !
        if(rt_incl_lines) then
           !
           ! Check which lines to include
           !
           ! ------------------------------------------------------------------
           ! Attila Juhasz
           ! lines_find_active_lines_leves -> if all energy levels are known - leiden
           ! format for line data
           ! lines_find_active_lines_linelist -> for linelist mode
           ! ------------------------------------------------------------------
           !   call lines_find_active_lines_levels(camera_nrfreq,             &
           !                   camera_frequencies,inu0,inu1,lines_maxshift)
           !
            if(lines_maxnrlevels.gt.0) then
                call lines_find_active_lines_levels(camera_nrfreq,             &
                     camera_frequencies,inu0,inu1,lines_maxshift)
            else
                call lines_find_active_lines_linelist(camera_nrfreq,             &
                     camera_frequencies,inu0,inu1,lines_maxshift)
            endif

           ! ------------------------------------------------------------------
           !
           ! If camera_catch_doppler_line.eq..true., then allocate the
           ! corner-based line quantities
           !
           if(camera_catch_doppler_line) then
              if(.not.(sources_vertex_dc_matches_active().and.allocated(sources_vertex_line_nup))) then
                 call sources_invalidate_vertex_cache()
                 if(allocated(sources_vertex_line_nup)) then
                    !$OMP PARALLEL
                    if(allocated(sources_local_line_ndown_curr)) deallocate(sources_local_line_ndown_curr)
                    if(allocated(sources_local_line_nup_curr)) deallocate(sources_local_line_nup_curr)
                    if(allocated(sources_local_line_ndown_prev)) deallocate(sources_local_line_ndown_prev)
                    if(allocated(sources_local_line_nup_prev)) deallocate(sources_local_line_nup_prev)
                    if(allocated(sources_local_line_ndown_end)) deallocate(sources_local_line_ndown_end)
                    if(allocated(sources_local_line_nup_end)) deallocate(sources_local_line_nup_end)
                    !$OMP END PARALLEL
                    deallocate(sources_cell_line_ndown)
                    deallocate(sources_cell_line_nup)
                    deallocate(sources_vertex_line_ndown)
                    deallocate(sources_vertex_line_nup)
                 endif
                 sources_vertex_lines_nractivetot = 0
                 do ispec=1,lines_nr_species
                    sources_vertex_lines_nractivetot = sources_vertex_lines_nractivetot + &
                         active_nrlines(ispec)
                 enddo
                 allocate(sources_vertex_line_nup(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                 allocate(sources_vertex_line_ndown(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                 allocate(sources_cell_line_nup(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                 allocate(sources_cell_line_ndown(1:sources_vertex_lines_nractivetot,1:amr_nr_vertices_max))
                 !$OMP PARALLEL
                 allocate(sources_local_line_nup_curr(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_ndown_curr(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_nup_prev(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_ndown_prev(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_nup_end(1:sources_vertex_lines_nractivetot))
                 allocate(sources_local_line_ndown_end(1:sources_vertex_lines_nractivetot))
                 !$OMP END PARALLEL
              endif
           endif
        endif
        !
        ! Message
        !
        write(stdo,*) 'Ray-tracing image for lambda = ', &
                1d4*cc/camera_frequencies(inu0),' micron...'
        !
        ! If we do second order integration of the transfer equation,
        ! we must compute the emissivities at the corner points of the
        ! cells (the vertex grid). 
        !
        if(camera_secondorder) then
           !
           ! Set some flags and values
           !
           sources_localobserver = camera_localobserver
           !
           ! Do some preparations 
           !
           if(.not.camera_localobserver) then
              !
              ! Set the direction vector, if observer is at infinity
              ! 
              ! Note: this is necessary only for the inclusion of the scattering
              !       source function from the Monte Carlo module. This is
              !       anyway unavailable for local observer mode. 
              !
              dirx = 0.d0
              diry = 0.d0
              dirz = 1.d0
              ybk  = diry
              zbk  = dirz
              diry = camera_observer_cos_theta * ybk - camera_observer_sin_theta * zbk
              dirz = camera_observer_sin_theta * ybk + camera_observer_cos_theta * zbk
              xbk  = dirx
              ybk  = diry
              dirx = camera_observer_cos_phi * xbk + camera_observer_sin_phi * ybk
              diry =-camera_observer_sin_phi * xbk + camera_observer_cos_phi * ybk
              if(abs(dirx**2+diry**2+dirz**2-1.d0).gt.1d-6) then
                 write(stdo,*) 'ERROR in camera module: direction vector not OK.'
                 write(stdo,*) dirx,diry,dirz
                 stop
              endif
              ray_cart_dirx = dirx
              ray_cart_diry = diry
              ray_cart_dirz = dirz
           else
              !
              ! Local observer mode, so set the observer position
              !
              sources_observer_position(:) = camera_observer_position(:)
           endif
           !
           ! Then call the subroutine
           !
           call sources_compute_snualphanu_at_vertices(inu0,camera_stokesvector)
        endif
        !
        ! Now make the image for this wavelength only
        !
        call camera_make_circ_image_sub(inu0,inu1)
        !
     enddo
     endif
     !
  endif
  !
  !--------------------------------------------------------------
  !        A sub-subroutine for making the image
  !--------------------------------------------------------------
  !
  cam_ray_precomp_valid = .false.
  call sources_clear_cell_cache()
  call sources_clear_vertex_multi()
  contains
  subroutine camera_make_circ_image_sub(inu00,inu11)
    implicit none
    integer :: inu00,inu11
    integer :: inuu,ir_l,iphi_l,inu_l,nf_tot,nf_tile,it0,it1
    logical :: flag_quv_too_big
    double precision :: r,px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l
    double precision :: dist_l,cdx_l,quvsq_l
    double precision :: cosphi_arr(1:camera_image_nphi),sinphi_arr(1:camera_image_nphi)
    double precision, allocatable :: intens_loc(:,:)
    !
    ! Precompute cos/sin(phi) once and tile 1st-order cell cache if eligible
    !
    do iphi_l=1,camera_image_nphi
       cosphi_arr(iphi_l) = cos(cim_pc(iphi_l))
       sinphi_arr(iphi_l) = sin(cim_pc(iphi_l))
    enddo
    nf_tot  = inu11 - inu00 + 1
    nf_tile = sources_cell_cache_max_nf(camera_stokesvector,camera_tracemode)
    if((nf_tile.le.0).or.(nf_tile.ge.nf_tot)) nf_tile = nf_tot
    flag_quv_too_big = .false.
    !
    do it0=inu00,inu11,nf_tile
       it1 = min(inu11, it0 + nf_tile - 1)
       call sources_build_cell_cache(it0,it1,camera_stokesvector,camera_tracemode)
       !
       !$OMP PARALLEL DEFAULT(SHARED) &
       !$OMP& PRIVATE(ir_l,iphi_l,r,px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l, &
       !$OMP& dist_l,cdx_l,inu_l,inuu,quvsq_l,intens_loc) &
       !$OMP& REDUCTION(.or.:flag_quv_too_big)
       allocate(intens_loc(1:camera_nrfreq,1:4))
       !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC, 8)
       do ir_l=1,camera_image_nr
          do iphi_l=1,camera_image_nphi
             r    = cim_rc(ir_l)
             px_l = r * cosphi_arr(iphi_l)
             py_l = r * sinphi_arr(iphi_l)
             call camera_set_ray(px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l,dist_l)
             if(incl_extlum.eq.0) then
                if(camera_stokesvector) then
                   intens_loc(it0:it1,1:4) = 0.d0
                else
                   intens_loc(it0:it1,1) = 0.d0
                endif
             else
                do inu_l=it0,it1
                   intens_loc(inu_l,1) = find_extlumintens_interpol(camera_frequencies(inu_l))
                   if(camera_stokesvector) intens_loc(inu_l,2:4) = 0.d0
                enddo
             endif
             call camera_serial_raytrace(camera_nrfreq,it0,it1,x_l,y_l,z_l,       &
                                         dirx_l,diry_l,dirz_l,dist_l,cdx_l,intens_loc, &
                                         need_celldxmin=.false.)
             camera_circ_image_iquv(ir_l,iphi_l,it0:it1,1) = intens_loc(it0:it1,1)
             if(camera_stokesvector) then
                camera_circ_image_iquv(ir_l,iphi_l,it0:it1,2) = intens_loc(it0:it1,2)
                camera_circ_image_iquv(ir_l,iphi_l,it0:it1,3) = intens_loc(it0:it1,3)
                camera_circ_image_iquv(ir_l,iphi_l,it0:it1,4) = intens_loc(it0:it1,4)
                do inuu=it0,it1
                   quvsq_l = intens_loc(inuu,2)**2 + &
                             intens_loc(inuu,3)**2 + &
                             intens_loc(inuu,4)**2
                   if(quvsq_l.gt.0.d0) then
                      if(intens_loc(inuu,1).eq.0.d0) then
                         write(stdo,*) 'INTERNAL ERROR: Q^2+U^2+V^2>0 but I=0...'
                         write(stdo,*) '    Warn author.'
                         stop
                      endif
                      quvsq_l = quvsq_l / intens_loc(inuu,1)**2
                      if(quvsq_l.gt.1.000001d0) then
                         flag_quv_too_big = .true.
                      endif
                   endif
                enddo
             endif
          enddo
       enddo
       !$OMP END DO
       deallocate(intens_loc)
       !$OMP END PARALLEL
       !
       ! Add the central star (star 1) for this wavelength tile
       !
       if((camera_incl_stars.ne.0).and.(nstars.ge.1)) then
          px_l = 0.d0
          py_l = 0.d0
          call camera_set_ray(px_l,py_l,x_l,y_l,z_l,dirx_l,diry_l,dirz_l,dist_l)
          x_l  = dirx_l * star_r(1)
          y_l  = diry_l * star_r(1)
          z_l  = dirz_l * star_r(1)
          do inu_l=it0,it1
             camera_intensity_iquv(inu_l,1) = &
                  find_starlight_interpol(camera_frequencies(inu_l),1)
             camera_intensity_iquv(inu_l,2:4) = 0.d0
          enddo
          call camera_serial_raytrace(camera_nrfreq,it0,it1,x_l,y_l,z_l, &
                                      dirx_l,diry_l,dirz_l,dist_l,cdx_l, &
                                      camera_intensity_iquv,need_celldxmin=.false.)
          do iphi_l=1,camera_image_nphi
             camera_circ_image_iquv(0,iphi_l,it0:it1,1) = camera_intensity_iquv(it0:it1,1)
             if(camera_stokesvector) then
                camera_circ_image_iquv(0,iphi_l,it0:it1,2) = camera_intensity_iquv(it0:it1,2)
                camera_circ_image_iquv(0,iphi_l,it0:it1,3) = camera_intensity_iquv(it0:it1,3)
                camera_circ_image_iquv(0,iphi_l,it0:it1,4) = camera_intensity_iquv(it0:it1,4)
             endif
          enddo
       else
          camera_circ_image_iquv(0,1:camera_image_nphi,it0:it1,:) = 0.d0
       endif
    enddo
    !
    if(flag_quv_too_big) then
       write(stdo,*) 'WARNING: While making an image, I found an instance of Q^2+U^2+V^2>I^2...'
    endif
    !
  end subroutine camera_make_circ_image_sub
  !
end subroutine camera_make_circ_image


!-------------------------------------------------------------------------
!                       WRITE CIRCULAR IMAGE
!-------------------------------------------------------------------------
subroutine camera_write_circ_image(noclip)
  implicit none
  integer :: ns,iinu,ir,iphi,is,nn,kk,iformat
  logical, optional :: noclip
  logical :: donoclip
  double precision :: dummy(1:4)
  !
  ! Interpret the noclip
  !
  donoclip = .false.
  if(present(noclip)) then
     donoclip = noclip
  endif
  !
  ! Open the file
  !
  if(writeimage_unformatted) then
     if(rto_style.eq.2) then
        open(unit=fflo,file='circimage.uout',form='unformatted')
     else
        open(unit=fflo,file='circimage.bout',status='replace',access='stream')
     endif
  else
     open(unit=fflo,file='circimage.out')
  endif
  !
  ! Decide how many of the Stokes components we have to write
  !
  if(camera_stokesvector) then
     ns=4
  else
     ns=1
  endif
  !
  ! Now decide whether unformatted or formatted
  !
  if(writeimage_unformatted) then
     if (rto_style.eq.2) then
        !
        ! Unformatted output (F77-Unformatted output, faster, more compact)
        !
        if(camera_stokesvector) then
           !if(camera_localobserver) then
           !   write(fflo) 4           ! Format number: size units in radian (angular) + Stokes
           !else
              write(fflo) 3           ! Format number: size units in cm (spatial size) + Stokes
           !endif
        else
           !if(camera_localobserver) then
           !   write(fflo) 2           ! Format number: size units in radian (angular)
           !else
              write(fflo) 1           ! Format number: size units in cm (spatial size)
           !endif
        endif
        write(fflo) camera_image_nr,camera_image_nphi
        write(fflo) camera_nrfreq
        write(fflo) (cim_ri(ir),ir=1,cim_nr+1)
        write(fflo) (cim_rc(ir),ir=1,cim_nr)
        write(fflo) (cim_pi(iphi),iphi=1,cim_np+1)
        write(fflo) (cim_pc(iphi),iphi=1,cim_np)
        write(fflo) (1d4*cc/camera_frequencies(iinu),iinu=1,camera_nrfreq)
        do iinu=1,camera_nrfreq
           do is=1,ns
              write(fflo) ((camera_circ_image_iquv(ir,iphi,iinu,is),  &
                          ir=0,camera_image_nr),iphi=1,camera_image_nphi)
           enddo
        enddo
     else
        !
        ! Unformatted output (C-compliant binary output, faster, more compact)
        !
        if(camera_stokesvector) then
           if(camera_localobserver) then
              iformat = 4           ! Format number: size units in radian (angular) + Stokes
           else
              iformat = 3           ! Format number: size units in cm (spatial size) + Stokes
           endif
        else
           if(camera_localobserver) then
              iformat = 2           ! Format number: size units in radian (angular)
           else
              iformat = 1           ! Format number: size units in cm (spatial size)
           endif
        endif
        write(fflo) iformat
        nn = camera_image_nr
        kk = camera_image_nphi
        write(fflo) nn, kk
        nn = camera_nrfreq
        write(fflo) nn
        write(fflo) (cim_ri(ir),ir=1,cim_nr+1)
        write(fflo) (cim_rc(ir),ir=1,cim_nr)
        write(fflo) (cim_pi(iphi),iphi=1,cim_np+1)
        write(fflo) (cim_pc(iphi),iphi=1,cim_np)
        write(fflo) (1d4*cc/camera_frequencies(iinu),iinu=1,camera_nrfreq)
        do iinu=1,camera_nrfreq
           do is=1,ns
              write(fflo) ((camera_circ_image_iquv(ir,iphi,iinu,is),  &
                          ir=0,camera_image_nr),iphi=1,camera_image_nphi)
           enddo
        enddo
     endif
  else
     !
     ! Standard: write it formatted way
     !
     if(camera_stokesvector) then
        if(camera_localobserver) then
           write(fflo,*) 4           ! Format number: size units in radian (angular)
        else
           write(fflo,*) 3           ! Format number: size units in cm (spatial size)
        endif
     else
        if(camera_localobserver) then
           write(fflo,*) 2           ! Format number: size units in radian (angular)
        else
           write(fflo,*) 1           ! Format number: size units in cm (spatial size)
        endif
     endif
     write(fflo,*) camera_image_nr,camera_image_nphi
     write(fflo,*) camera_nrfreq
     write(fflo,*) ' '
     write(fflo,320) (cim_ri(ir),ir=0,cim_nr+1)
     write(fflo,*) ' '
     write(fflo,320) (cim_rc(ir),ir=0,cim_nr)
     write(fflo,*) ' '
     write(fflo,320) (cim_pi(iphi),iphi=1,cim_np+1)
     write(fflo,*) ' '
     write(fflo,320) (cim_pc(iphi),iphi=1,cim_np)
     write(fflo,*) ' '
     write(fflo,320) (1d4*cc/camera_frequencies(iinu),iinu=1,camera_nrfreq)
320  format(E21.14)
     write(fflo,*) ' '
     do iinu=1,camera_nrfreq
        do iphi=1,camera_image_nphi
           do ir=0,camera_image_nr
              if(ns.eq.1) then
                 if((camera_circ_image_iquv(ir,iphi,iinu,1).gt.1d-97).or.donoclip) then
                    write(fflo,333) camera_circ_image_iquv(ir,iphi,iinu,1)
333                 format(E21.14)
                 else
                    write(fflo,*) 0.d0
                 endif
              else
                 dummy(1:4) = camera_circ_image_iquv(ir,iphi,iinu,1:4)
                 do is=1,ns
                    if((abs(dummy(is)).le.1d-97).and.(.not.donoclip)) then
                       dummy(is) = 0.d0
                    endif
                 enddo
                 write(fflo,334) dummy(1:4)
334              format(4(E21.14,1X))
              endif
           enddo
        enddo
        write(fflo,*) ' '
     enddo
  endif
  !
  ! Close file
  !
  close(1)
  !
end subroutine camera_write_circ_image


!-------------------------------------------------------------------------
!              MAKE A SPECTRUM USING THE CIRCULAR IMAGES
!-------------------------------------------------------------------------
subroutine camera_make_circ_spectrum()
  use constants_module
  implicit none
  integer :: inu,ierr,backup_nrfreq
  integer :: backup_lines_mode
  double precision :: pdx,pdy,factor,r_colarea,r,eps,hsx_bk,hsy_bk
  double precision :: flux(1:4)
  integer :: apinu,irout,ir,iphi
  integer :: iact
  logical :: redo
  !
  ! Check
  !
  if((igrid_coord.lt.100).or.(igrid_coord.ge.200)) then
     write(stdo,*) 'ERROR: Spectrum made with circular images only possible ', &
          'for spherical coordinates'
     stop
  endif
  if(rt_incl_lines.and.(lines_maxshift.le.0.d0)) then
     write(stdo,*) 'INTERNAL ERROR in lines: lines_maxshift variable not set'
     stop
  endif
  if((camera_nrfreq.le.0).or.(.not.allocated(camera_frequencies))) then
     write(stdo,*) 'ERROR: Somehow the frequencies for the spectrum are not set.'
     stop
  endif
  if(camera_localobserver) then
     write(stdo,*) 'ABORTING: For the moment we do not allow the making of a spectrum'
     write(stdo,*) '          in the local observer mode. Use observer at infinity mode,'
     write(stdo,*) '          for instance by specifying the incl and phi on the '
     write(stdo,*) '          command line and setting the image size with sizeau or sizepc.'
     stop
  endif
  if((((scattering_mode.ne.0).and.(.not.camera_scatsrc_allfreq)).or.   &
      camera_secondorder).and.(lines_mode.lt.-1).and.rt_incl_lines) then
     write(stdo,*)    '===> Warning: Combination of modes that may make RADMC-3D very slow... Here is why:'
     if((scattering_mode.ne.0).and.(.not.camera_scatsrc_allfreq)) then
        write(stdo,*) '     You are including dust scattering (doing it freq-by-freq), which means that'
     else
        if(camera_catch_doppler_line) then
           write(stdo,*) '     You are using the doppler catching mode, which requires second order '
           write(stdo,*) '     integration of the RT equation, which (for memory reasons) means that'
        else
           write(stdo,*) '     You are using second order integration of the RT equation,'
           write(stdo,*) '     which (for memory reasons) means that:'
        endif
     endif
     write(stdo,*) '     RADMC-3D must make one image for each frequency at a time to compute each '
     write(stdo,*) '     point of the spectrum. At the same time you use on-the-fly computation of'
     write(stdo,*) '     the line level populations, which are not stored. If you have 100 frequencies'
     write(stdo,*) '     in your spectrum, this means that 100 times an image is made, and a 100 times'
     write(stdo,*) '     the populations are RECALCULATED. If the population calculation is heavy, this'
     write(stdo,*) '     means that you waste a huge amount of time. You may want to calculate these'
     write(stdo,*) '     populations ONCE and store them, which can be done using a positive lines_mode'
     write(stdo,*) '     number (see manual). This may require a lot of memory if you have a molecule'
     write(stdo,*) '     with many levels. To overcome this, you can tell RADMC-3D to store only a subset'
     write(stdo,*) '     of the computed level populations: Only those related to the line you wish to'
     write(stdo,*) '     model. See manual.'
  endif
  !
  ! Set some other values
  !
  camera_localobserver = .false.      ! Spectra only for observer at infinity for now
  camera_tracemode = 1
  !
  ! Check if the aperture file is present and read if needed
  !
  if(camera_use_aperture_info) then
     !
     ! Read the file aperture_info.inp
     ! 
     call camera_read_aperture_info()
     if(.not.allocated(camera_aperture_freq)) stop 8341
     if(.not.allocated(camera_aperture_radius_collectarea)) stop 8342
     !
     ! Check if the current wavelengths are all within range
     !
     if((max(camera_frequencies(1),camera_frequencies(camera_nrfreq)).gt.           &
         max(camera_aperture_freq(1),camera_aperture_freq(camera_aperture_nf))).or. &
        (min(camera_frequencies(1),camera_frequencies(camera_nrfreq)).lt.           &
         min(camera_aperture_freq(1),camera_aperture_freq(camera_aperture_nf)))) then
        write(stdo,*) 'ERROR while making spectrum with aperture information:'
        write(stdo,*) '      The aperture information does not cover all wavelengths'
        write(stdo,*) '      that are to be used for the spectrum.'
        stop
     endif
  endif
  !
  ! If the dust emission is included, then make sure the dust data,
  ! density and temperature are read. If yes, do not read again.
  !
  if(rt_incl_dust) then
     call read_dustdata(1)
     call read_dust_density(1)
     call read_dust_temperature(1)
     if(alignment_mode.ne.0) then
        call aligned_grains_init(1)
     endif
  endif
  !
  ! If line emission is included, then make sure the line data are
  ! read. If yes, then do not read it again.
  !
  if(rt_incl_lines) then
     call read_lines_all(1)
  endif
  !
  ! Now make all the circular images
  !
  call camera_make_circ_image()
  !
  ! Now calculate the flux for each of these images
  !
  do inu=1,camera_nrfreq
     !
     ! First find the maximum ir up to which to integrate (aperture)
     !
     if(camera_use_aperture_info) then
        !
        ! Include only the part of the image that lies within the
        ! aperture radius
        !
        call hunt(camera_aperture_freq,camera_aperture_nf, &
                  camera_frequencies(inu),apinu)
        if((apinu.lt.1).or.(apinu.ge.camera_aperture_nf)) then
           write(stdo,*) 'INTERNAL ERROR in spectrum: aperture index out of range...'
           stop 6398
        endif
        eps = (log(camera_frequencies(1))-log(camera_aperture_freq(apinu))) / &
              (log(camera_aperture_freq(apinu+1))-log(camera_aperture_freq(apinu)))
        if((eps.lt.0.d0).or.(eps.gt.1.d0)) stop 6399
        r_colarea = exp((1.d0-eps) * log(camera_aperture_radius_collectarea(apinu)) + &
                    eps * log(camera_aperture_radius_collectarea(apinu+1)))
        !
        ! Convert this radius from arcsec into cm for this image, using the
        ! distance specified by the observer
        !
        r_colarea = r_colarea * AU * camera_observer_distance_pc
        call hunt(cim_ri,cim_nr,r_colarea,irout)
        if(irout.lt.1) irout=0
        if(irout.gt.cim_nr) irout=cim_nr
     else
        !
        ! Include the entire image
        !
        irout = cim_nr
     endif
     !
     ! Now calculate the flux
     !
     flux(1:4) = 0.d0
     do ir=0,irout
        do iphi=1,cim_np
           flux(1:4) = flux(1:4) + cim_surfarea(ir,iphi)*camera_circ_image_iquv(ir,iphi,inu,1:4)
        enddo
     enddo
     flux(:) = flux(:) / ( parsec**2 )
     !
     ! Put this into the spectrum
     !
     camera_spectrum_iquv(inu,:)   = flux(:)
  enddo
  !
end subroutine camera_make_circ_spectrum



!==========================================================================
!                   ALIGNED GRAINS POLARIZATION STUFF
!==========================================================================


!-----------------------------------------------------------------------
!      FIRST ORDER INTEGRATION OF RT EQUATION WITH ALIGNED GRAINS
!-----------------------------------------------------------------------
subroutine pol_integrate_rt_aligned(int_iquv,dir,svec,aligndir,aligneff,inu0,inu1,  &
                                    src0,alp0,dustdens,dusttemp,ds)
  implicit none
  integer :: iop,inu0,inu1,inu,ispec
  double precision :: int_iquv(1:sources_nrfreq,1:4)
  double precision :: src0(1:sources_nrfreq,1:4),alp0(1:sources_nrfreq)
  double precision :: dustdens(1:dust_nr_species),dusttemp(1:dust_nr_species)
  double precision :: dir(1:3),svec(1:3),aligndir(1:3),aligneff,aligneff1,ds,freq
  double precision :: salign(1:3),dum
  double precision :: aligned_iquv(1:4),aligned_opuv(1:4)
  double precision :: aligned_jnu_iquv(1:4),aligned_jnu_opuv(1:4)
  double precision :: cosa,sina,cos2a,sin2a,cosb
  double precision :: alpabs,para_alpabs,orth_alpabs,epspo,bpl
  double precision :: para_alpabs_eff,orth_alpabs_eff
  double precision :: aligned_alpha_opuv(1:4),xp(1:4)
  double precision :: aligned_snu_opuv(1:4),exptau_opuv(1:4),exptau1_opuv(1:4)
  double precision :: xx_bpl,invT_bpl,om_epspo,dd_sp,dt_sp
  double precision, parameter :: explargest = 709.78271d0
  integer :: k_op
  !
  if(debug_check_all.eq.1) then
     dum = aligndir(1)*aligndir(1)+aligndir(2)*aligndir(2)+aligndir(3)*aligndir(3)
     if(abs(dum-1.d0).gt.1d-6) stop 30511
     dum = svec(1)*svec(1)+svec(2)*svec(2)+svec(3)*svec(3)
     if(abs(dum-1.d0).gt.1d-6) stop 30512
     dum = dir(1)*dir(1)+dir(2)*dir(2)+dir(3)*dir(3)
     if(abs(dum-1.d0).gt.1d-6) stop 30513
  endif
  !
  ! Calculate the cos(eta) between the line-of-sight direction and the alignment direction.
  !
  cosb      = aligndir(1)*dir(1) + aligndir(2)*dir(2) + aligndir(3)*dir(3)
  salign(1) = aligndir(1) - cosb*dir(1)
  salign(2) = aligndir(2) - cosb*dir(2)
  salign(3) = aligndir(3) - cosb*dir(3)
  dum       = sqrt(salign(1)*salign(1) + salign(2)*salign(2) + salign(3)*salign(3))
  if(dum.lt.1d-8) then
     salign(1) = svec(1)
     salign(2) = svec(2)
     salign(3) = svec(3)
  else
     dum = 1.d0 / dum
     salign(1) = salign(1) * dum
     salign(2) = salign(2) * dum
     salign(3) = salign(3) * dum
  endif
  if(debug_check_all.eq.1) then
     dum = salign(1)*dir(1) + salign(2)*dir(2) + salign(3)*dir(3)
     if(abs(dum).gt.1d-4) stop 30514
     dum = salign(1)*salign(1) + salign(2)*salign(2) + salign(3)*salign(3)
     if(abs(dum-1.d0).gt.1d-4) stop 30515
  endif
  cosb = abs(cosb)
  if(debug_check_all.eq.1) then
     if(cosb.gt.1.0001d0) stop 30517
  endif
  if(cosb.ge.1.d0) cosb = 0.999999d0
  !
  call hunt(sources_align_mu,sources_align_munr,cosb,iop)
  if(iop.ge.sources_align_munr) then
     if(cosb.eq.sources_align_mu(sources_align_munr)) then
        iop = sources_align_munr-1
     else
        write(stdo,*) sources_align_mu(:),cosb
        stop 30518
     endif
  endif
  epspo = (cosb-sources_align_mu(iop)) /                  &
          (sources_align_mu(iop+1)-sources_align_mu(iop)) 
  om_epspo = 1.d0 - epspo
  aligneff1 = 1.d0 - aligneff
  if(debug_check_all.eq.1) then
     if(epspo.gt.1.d0) stop 30519
     if(epspo.lt.0.d0) stop 30520
  endif
  cosa = salign(1)*svec(1) + salign(2)*svec(2) + salign(3)*svec(3)
  sina = ( svec(2)*salign(3) - svec(3)*salign(2) ) * dir(1) + &
         ( svec(3)*salign(1) - svec(1)*salign(3) ) * dir(2) + &
         ( svec(1)*salign(2) - svec(2)*salign(1) ) * dir(3)
  cos2a = cosa**2 - sina**2
  sin2a = 2d0*sina*cosa
  if(debug_check_all.eq.1) then
     dum = cos2a*cos2a + sin2a*sin2a
     if(abs(dum-1.0).gt.1d-6) stop 30516
  endif
  !
  ! Now loop over frequency
  !
  do inu=inu0,inu1
     aligned_iquv(1) =  int_iquv(inu,1)
     aligned_iquv(2) =  int_iquv(inu,2)*cos2a + int_iquv(inu,3)*sin2a
     aligned_iquv(3) = -int_iquv(inu,2)*sin2a + int_iquv(inu,3)*cos2a
     aligned_iquv(4) =  int_iquv(inu,4)
     aligned_opuv(1) =  0.5d0 * ( aligned_iquv(1) + aligned_iquv(2) )
     aligned_opuv(2) =  0.5d0 * ( aligned_iquv(1) - aligned_iquv(2) )
     aligned_opuv(3) =  aligned_iquv(3) 
     aligned_opuv(4) =  aligned_iquv(4) 
     aligned_jnu_iquv(1) =  src0(inu,1) * alp0(inu)
     aligned_jnu_iquv(2) = ( src0(inu,2)*cos2a + src0(inu,3)*sin2a ) * alp0(inu)
     aligned_jnu_iquv(3) = (-src0(inu,2)*sin2a + src0(inu,3)*cos2a ) * alp0(inu)
     aligned_jnu_iquv(4) =  src0(inu,4) * alp0(inu)
     aligned_jnu_opuv(1)  =  0.5d0 * ( aligned_jnu_iquv(1) + aligned_jnu_iquv(2) )
     aligned_jnu_opuv(2)  =  0.5d0 * ( aligned_jnu_iquv(1) - aligned_jnu_iquv(2) )
     aligned_jnu_opuv(3)  =  aligned_jnu_iquv(3) 
     aligned_jnu_opuv(4)  =  aligned_jnu_iquv(4) 
     aligned_alpha_opuv(:) = alp0(inu)
     do ispec=1,dust_nr_species
        dd_sp = dustdens(ispec)
        if(dd_sp.le.0.d0) cycle
        alpabs = dd_sp * sources_dustkappa_a(inu,ispec)
        orth_alpabs = alpabs *                                    &
             ( om_epspo*sources_align_orth(iop,inu,ispec) +       &
                  epspo*sources_align_orth(iop+1,inu,ispec) )
        para_alpabs = alpabs *                                    &
             ( om_epspo*sources_align_para(iop,inu,ispec) +       &
                  epspo*sources_align_para(iop+1,inu,ispec) )
        orth_alpabs_eff = aligneff*orth_alpabs + aligneff1*alpabs
        para_alpabs_eff = aligneff*para_alpabs + aligneff1*alpabs
        dum                   = 0.5d0 * ( orth_alpabs_eff + para_alpabs_eff )
        aligned_alpha_opuv(1) = aligned_alpha_opuv(1) + orth_alpabs_eff
        aligned_alpha_opuv(2) = aligned_alpha_opuv(2) + para_alpabs_eff
        aligned_alpha_opuv(3) = aligned_alpha_opuv(3) + dum
        aligned_alpha_opuv(4) = aligned_alpha_opuv(4) + dum
        dt_sp = dusttemp(ispec)
        if(dt_sp.gt.0.d0) then
           xx_bpl = sources_hnu_over_k(inu) / dt_sp
           if(xx_bpl.le.explargest) then
              bpl = sources_bplanck_pref(inu) / (exp(xx_bpl) - 1.d0) + 1.d-290
              aligned_jnu_opuv(1) = aligned_jnu_opuv(1) + 0.5d0*orth_alpabs_eff*bpl
              aligned_jnu_opuv(2) = aligned_jnu_opuv(2) + 0.5d0*para_alpabs_eff*bpl
           endif
        endif
     enddo
     aligned_snu_opuv(:) = aligned_jnu_opuv(:)/(aligned_alpha_opuv(:)+1d-40)
     xp(:)               = aligned_alpha_opuv(:)*ds
     do k_op=1,4
        if(xp(k_op).gt.1d-5) then
           if(xp(k_op).gt.700.d0) then
              exptau_opuv(k_op)  = 0.d0
              exptau1_opuv(k_op) = 1.d0
           else
              exptau_opuv(k_op)  = exp(-xp(k_op))
              exptau1_opuv(k_op) = 1.d0 - exptau_opuv(k_op)
           endif
        else
           exptau1_opuv(k_op) = xp(k_op)
           exptau_opuv(k_op)  = 1.d0 - xp(k_op)*(1.d0 - xp(k_op)*(0.5d0 - xp(k_op)*0.16666666666666666d0))
        endif
     enddo
     aligned_opuv(:) = exptau_opuv(:)*aligned_opuv(:) + exptau1_opuv(:)*aligned_snu_opuv(:)
     aligned_iquv(1) = aligned_opuv(1) + aligned_opuv(2)
     aligned_iquv(2) = aligned_opuv(1) - aligned_opuv(2)
     aligned_iquv(3) = aligned_opuv(3)
     aligned_iquv(4) = aligned_opuv(4)
     int_iquv(inu,1) =  aligned_iquv(1)
     int_iquv(inu,2) =  aligned_iquv(2)*cos2a - aligned_iquv(3)*sin2a
     int_iquv(inu,3) =  aligned_iquv(2)*sin2a + aligned_iquv(3)*cos2a
     int_iquv(inu,4) =  aligned_iquv(4)
  enddo
  !
end subroutine pol_integrate_rt_aligned


!-----------------------------------------------------------------------
!      FAST LOCK-FREE SCIENTIFIC FORMATTERS FOR ASCII IMAGE OUTPUT
!-----------------------------------------------------------------------
subroutine camera_init_pow10()
  implicit none
  integer :: i
  if(cam_pow10_init) return
  do i=-105,105
     cam_pow10_tab(i) = 10.d0**i
  enddo
  cam_pow10_init = .true.
end subroutine camera_init_pow10


pure subroutine camera_fmt_e21_14(val, s, ok)
  implicit none
  double precision, intent(in) :: val
  character(len=21), intent(out) :: s
  logical, intent(out) :: ok
  double precision :: av, m
  integer :: e, ae, r
  integer(kind=8) :: q, q1
  ok = .true.
  if(val.eq.0.d0) then
     s = ' 0.00000000000000E+00'
     return
  endif
  if(val.lt.0.d0) then
     s(1:1) = '-'
     av = -val
  else
     s(1:1) = ' '
     av = val
  endif
  if(.not.(av.ge.1.d-98 .and. av.le.1.d98)) then
     ok = .false.
     return
  endif
  e = floor(log10(av)) + 1
  if(e.lt.-99 .or. e.gt.99) then
     ok = .false.
     return
  endif
  if(e.ge.0) then
     m = av / cam_pow10_tab(e)
  else
     m = av * cam_pow10_tab(-e)
  endif
  if(m.ge.1.d0) then
     m = m * 0.1d0
     e = e + 1
  elseif(m.lt.0.1d0) then
     m = m * 10.d0
     e = e - 1
  endif
  q = nint(m * 1.d14, kind=8)
  if(q.ge.100000000000000_8) then
     q = 10000000000000_8
     e = e + 1
  endif
  if(e.lt.-99 .or. e.gt.99) then
     ok = .false.
     return
  endif
  s(2:3) = '0.'
  q1 = q / 100_8; r = int(q - q1 * 100_8); s(16:17) = cam_dig2(r); q = q1
  q1 = q / 100_8; r = int(q - q1 * 100_8); s(14:15) = cam_dig2(r); q = q1
  q1 = q / 100_8; r = int(q - q1 * 100_8); s(12:13) = cam_dig2(r); q = q1
  q1 = q / 100_8; r = int(q - q1 * 100_8); s(10:11) = cam_dig2(r); q = q1
  q1 = q / 100_8; r = int(q - q1 * 100_8); s(8:9)   = cam_dig2(r); q = q1
  q1 = q / 100_8; r = int(q - q1 * 100_8); s(6:7)   = cam_dig2(r); q = q1
  s(4:5) = cam_dig2(int(q))
  s(18:18) = 'E'
  if(e.ge.0) then
     s(19:19) = '+'
     ae = e
  else
     s(19:19) = '-'
     ae = -e
  endif
  s(20:21) = cam_dig2(ae)
end subroutine camera_fmt_e21_14


pure subroutine camera_fmt_e13_6(val, s, ok)
  implicit none
  double precision, intent(in) :: val
  character(len=13), intent(out) :: s
  logical, intent(out) :: ok
  double precision :: av, m
  integer :: e, ae, r
  integer(kind=8) :: q, q1
  ok = .true.
  if(val.eq.0.d0) then
     s = ' 0.000000E+00'
     return
  endif
  if(val.lt.0.d0) then
     s(1:1) = '-'
     av = -val
  else
     s(1:1) = ' '
     av = val
  endif
  if(.not.(av.ge.1.d-98 .and. av.le.1.d98)) then
     ok = .false.
     return
  endif
  e = floor(log10(av)) + 1
  if(e.lt.-99 .or. e.gt.99) then
     ok = .false.
     return
  endif
  if(e.ge.0) then
     m = av / cam_pow10_tab(e)
  else
     m = av * cam_pow10_tab(-e)
  endif
  if(m.ge.1.d0) then
     m = m * 0.1d0
     e = e + 1
  elseif(m.lt.0.1d0) then
     m = m * 10.d0
     e = e - 1
  endif
  q = nint(m * 1.d6, kind=8)
  if(q.ge.1000000_8) then
     q = 100000_8
     e = e + 1
  endif
  if(e.lt.-99 .or. e.gt.99) then
     ok = .false.
     return
  endif
  s(2:3) = '0.'
  q1 = q / 100_8; r = int(q - q1 * 100_8); s(8:9) = cam_dig2(r); q = q1
  q1 = q / 100_8; r = int(q - q1 * 100_8); s(6:7) = cam_dig2(r); q = q1
  s(4:5) = cam_dig2(int(q))
  s(10:10) = 'E'
  if(e.ge.0) then
     s(11:11) = '+'
     ae = e
  else
     s(11:11) = '-'
     ae = -e
  endif
  s(12:13) = cam_dig2(ae)
end subroutine camera_fmt_e13_6


subroutine camera_write_tausurface_3d()
  implicit none
  character(len=43), allocatable :: tbuf(:,:)
  integer :: iinu, imy
  integer(c_int) :: nxc
  logical :: par_fmt
  !
  open(unit=1,file='tausurface_3d.out',status='replace')
  write(1,*) 1  ! Format number
  write(1,*) camera_image_nx,camera_image_ny
  write(1,*) camera_nrfreq
  write(1,'(E21.14)') (1d4*cc/camera_frequencies(iinu),iinu=1,camera_nrfreq)
  write(1,*) ' '
  close(1)
  !
  open(unit=1,file='tausurface_3d.out',status='old',position='append', &
       access='stream',form='unformatted')
  allocate(tbuf(1:camera_image_nx,1:camera_image_ny))
  nxc     = int(camera_image_nx, c_int)
  par_fmt = (camera_image_nx * camera_image_ny .ge. 4096)
  !$OMP PARALLEL IF(par_fmt) DEFAULT(SHARED) PRIVATE(iinu,imy)
  do iinu=1,camera_nrfreq
     !$OMP DO SCHEDULE(STATIC)
     do imy=1,camera_image_ny
        call radmc_fmt_e13_6_t3d_row(nxc, &
             camera_tausurface_x(1,imy,iinu), &
             camera_tausurface_y(1,imy,iinu), &
             camera_tausurface_z(1,imy,iinu), tbuf(1,imy))
     enddo
     !$OMP END DO
     !$OMP SINGLE
     write(1) tbuf
     !$OMP END SINGLE
  enddo
  !$OMP END PARALLEL
  deallocate(tbuf)
  close(1)
end subroutine camera_write_tausurface_3d



end module camera_module



