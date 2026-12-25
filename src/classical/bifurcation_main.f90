! Periodic-orbit bifurcation diagram of the classical kicked top.
! Usage: kicked_top_bifurcation [namelist file]   (default config_bifurcation.nml)
! Finds fixed points (period 1) and period-2 / period-4 orbits of F(s) on the
! unit sphere across k in [k_min, k_max] via tangent-plane Newton iteration,
! classifies stability from the monodromy trace Tr(DF^p) (|Tr| < 2: elliptic /
! stable, |Tr| > 2: hyperbolic / unstable), and writes bifurcation.dat.
program kicked_top_bifurcation
  use kinds_mod, only: wp, pi
  use sphere_mod, only: spherical_to_cartesian, equal_area_grid
  use io_utils_mod, only: check_nml_read, make_dir
  use map_mod, only: kick, kick_tangent
  implicit none

  integer, parameter :: str_len = 256
  integer, parameter :: max_pts = 4096
  integer, parameter :: periods(3) = [1, 2, 4]
  real(wp), parameter :: newton_tol = 1.0e-11_wp
  real(wp), parameter :: dup_tol = 1.0e-5_wp
  real(wp), parameter :: period_tol = 1.0e-6_wp
  integer, parameter :: max_iter = 40

  character(len=str_len) :: cfg_path, out_dir
  real(wp) :: h, k_min, k_max
  integer :: n_k, n_theta, n_phi

  real(wp), allocatable :: theta_grid(:), phi_grid(:), base_seeds(:,:)
  real(wp), allocatable :: seeds(:,:), cand(:,:)
  logical, allocatable :: ok(:)
  real(wp) :: prev_pts(3, max_pts), cur_pts(3, max_pts), cur_tr(max_pts)
  integer :: cur_per(max_pts), cur_stab(max_pts)
  integer :: n_prev, n_cur, n_base, n_seeds
  integer :: ik, ip, iseed, i, p, p_min, u, ios, total_rows
  real(wp) :: k, s(3), tr

  namelist /bifurcation/ h, k_min, k_max, n_k, n_theta, n_phi
  namelist /output/ out_dir

  h = pi / 2.0_wp
  k_min = 0.0_wp
  k_max = 7.0_wp
  n_k = 351
  n_theta = 16
  n_phi = 16
  out_dir = 'output'

  cfg_path = 'config_bifurcation.nml'
  if (command_argument_count() >= 1) call get_command_argument(1, cfg_path)

  open(newunit=u, file=trim(cfg_path), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'bifurcation: cannot open namelist file '//trim(cfg_path)
  read(u, nml=bifurcation, iostat=ios)
  call check_nml_read(ios, 'bifurcation', 'bifurcation')
  rewind(u)
  read(u, nml=output, iostat=ios)
  call check_nml_read(ios, 'output', 'bifurcation')
  close(u)

  if (n_k < 1) error stop 'bifurcation: n_k must be >= 1'
  if (n_theta < 1 .or. n_phi < 1) error stop 'bifurcation: n_theta and n_phi must be >= 1'

  allocate(theta_grid(n_theta*n_phi), phi_grid(n_theta*n_phi))
  call equal_area_grid(n_theta, n_phi, theta_grid, phi_grid)

  ! Base seeds: equal-area grid + poles (+/- x_hat) + small offsets around poles
  n_base = n_theta*n_phi + 6
  allocate(base_seeds(3, n_base))
  do i = 1, n_theta*n_phi
    base_seeds(:, i) = spherical_to_cartesian(theta_grid(i), phi_grid(i))
  end do
  base_seeds(:, n_theta*n_phi + 1) = [ 1.0_wp,  0.0_wp,  0.0_wp]
  base_seeds(:, n_theta*n_phi + 2) = [-1.0_wp,  0.0_wp,  0.0_wp]
  base_seeds(:, n_theta*n_phi + 3) = normalize([ 1.0_wp,  0.05_wp,  0.05_wp])
  base_seeds(:, n_theta*n_phi + 4) = normalize([ 1.0_wp, -0.05_wp, -0.05_wp])
  base_seeds(:, n_theta*n_phi + 5) = normalize([-1.0_wp,  0.05_wp, -0.05_wp])
  base_seeds(:, n_theta*n_phi + 6) = normalize([-1.0_wp, -0.05_wp,  0.05_wp])

  call make_dir(out_dir)
  open(newunit=u, file=trim(out_dir)//'/bifurcation.dat', status='replace', action='write')
  write(u, '(a,f0.6,a,f0.6,a,f0.6)') '# h = ', h, ', k = ', k_min, ' .. ', k_max
  write(u, '(a)') '# k period stable phi Z X Y trace'

  n_prev = 0
  total_rows = 0

  do ik = 1, n_k
    if (n_k == 1) then
      k = k_min
    else
      k = k_min + (k_max - k_min) * real(ik - 1, wp) / real(n_k - 1, wp)
    end if

    n_seeds = n_base + n_prev
    allocate(seeds(3, n_seeds), cand(3, n_seeds), ok(n_seeds))
    seeds(:, 1:n_base) = base_seeds
    if (n_prev > 0) seeds(:, n_base+1:n_seeds) = prev_pts(:, 1:n_prev)

    n_cur = 0
    do ip = 1, size(periods)
      p = periods(ip)

      !$omp parallel do default(none) shared(seeds, cand, ok, n_seeds, p, h, k) private(iseed)
      do iseed = 1, n_seeds
        call newton_sphere(seeds(:, iseed), p, h, k, cand(:, iseed), ok(iseed))
      end do
      !$omp end parallel do

      do iseed = 1, n_seeds
        if (.not. ok(iseed)) cycle
        s = cand(:, iseed)
        p_min = minimal_period(s, p, h, k)
        if (is_duplicate(s, cur_pts, n_cur)) cycle

        tr = monodromy_trace(s, p_min, h, k)
        call add_orbit(s, p_min, tr, h, k, cur_pts, cur_per, cur_stab, cur_tr, n_cur)
      end do
    end do

    do i = 1, n_cur
      write(u, '(es23.15e3,1x,i0,1x,i0,6(1x,es23.15e3))') &
        k, cur_per(i), cur_stab(i), &
        atan2(cur_pts(2, i), cur_pts(1, i)), cur_pts(3, i), &
        cur_pts(1, i), cur_pts(2, i), cur_tr(i)
      total_rows = total_rows + 1
    end do

    n_prev = n_cur
    if (n_prev > 0) prev_pts(:, 1:n_prev) = cur_pts(:, 1:n_prev)
    deallocate(seeds, cand, ok)
  end do

  close(u)
  write(*, '(a,i0,a,i0,a)') 'kicked_top_bifurcation: ', n_k, ' k-values, ', total_rows, &
    ' orbit points -> '//trim(out_dir)//'/bifurcation.dat'

contains

  pure function normalize(v) result(u_vec)
    real(wp), intent(in) :: v(3)
    real(wp) :: u_vec(3)
    real(wp) :: nrm
    nrm = sqrt(dot_product(v, v))
    u_vec = v / nrm
  end function normalize

  pure function cross(a, b) result(c)
    real(wp), intent(in) :: a(3), b(3)
    real(wp) :: c(3)
    c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
  end function cross

  ! Orthonormal basis (e1, e2) of the tangent plane T_s S^2.
  pure subroutine tangent_basis(s, e1, e2)
    real(wp), intent(in) :: s(3)
    real(wp), intent(out) :: e1(3), e2(3)
    real(wp) :: ref(3)
    if (abs(s(3)) < 0.9_wp) then
      ref = [0.0_wp, 0.0_wp, 1.0_wp]
    else
      ref = [1.0_wp, 0.0_wp, 0.0_wp]
    end if
    e1 = normalize(cross(ref, s))
    e2 = cross(s, e1)
  end subroutine tangent_basis

  ! Applies F^p(s) and propagates two tangent vectors through DF^p(s).
  pure subroutine kick_p_and_tangent(s0, p, h, k, sp, w1, w2)
    real(wp), intent(in) :: s0(3), h, k
    integer, intent(in) :: p
    real(wp), intent(out) :: sp(3), w1(3), w2(3)
    real(wp) :: e1(3), e2(3)
    integer :: j

    call tangent_basis(s0, e1, e2)
    sp = s0
    w1 = e1
    w2 = e2
    do j = 1, p
      w1 = kick_tangent(sp, w1, h, k)
      w2 = kick_tangent(sp, w2, h, k)
      sp = kick(sp, h, k)
    end do
  end subroutine kick_p_and_tangent

  ! Tangent-plane Newton iteration for F^p(s) = s on the unit sphere.
  pure subroutine newton_sphere(s_init, p, h, k, s_sol, converged)
    real(wp), intent(in) :: s_init(3), h, k
    integer, intent(in) :: p
    real(wp), intent(out) :: s_sol(3)
    logical, intent(out) :: converged
    real(wp) :: s(3), sp(3), e1(3), e2(3), w1(3), w2(3), diff(3)
    real(wp) :: r1, r2, a11, a12, a21, a22, det, d1, d2, step_len, res
    integer :: it

    s = normalize(s_init)
    converged = .false.

    do it = 1, max_iter
      call tangent_basis(s, e1, e2)
      call kick_p_and_tangent(s, p, h, k, sp, w1, w2)
      diff = sp - s
      res = sqrt(dot_product(diff, diff))
      if (res < newton_tol) then
        s_sol = s
        converged = .true.
        return
      end if
      ! Avoid antipodal trap where projection onto T_s S^2 vanishes
      if (dot_product(sp, s) < -0.99_wp) return

      r1 = dot_product(diff, e1)
      r2 = dot_product(diff, e2)
      a11 = dot_product(e1, w1) - 1.0_wp
      a12 = dot_product(e1, w2)
      a21 = dot_product(e2, w1)
      a22 = dot_product(e2, w2) - 1.0_wp

      det = a11*a22 - a12*a21
      if (abs(det) < 1.0e-12_wp) return

      d1 = -( a22*r1 - a12*r2) / det
      d2 = -(-a21*r1 + a11*r2) / det
      step_len = sqrt(d1*d1 + d2*d2)
      if (step_len > 0.3_wp) then
        d1 = d1 * (0.3_wp / step_len)
        d2 = d2 * (0.3_wp / step_len)
      end if

      s = normalize(s + d1*e1 + d2*e2)
    end do
  end subroutine newton_sphere

  ! Minimal period dividing p (for p in {1, 2, 4}).
  pure function minimal_period(s0, p, h, k) result(p_min)
    real(wp), intent(in) :: s0(3), h, k
    integer, intent(in) :: p
    integer :: p_min
    real(wp) :: s(3), diff(3)
    integer :: j

    s = s0
    p_min = p
    do j = 1, p - 1
      s = kick(s, h, k)
      if (mod(p, j) == 0) then
        diff = s - s0
        if (sqrt(dot_product(diff, diff)) < period_tol) then
          p_min = j
          return
        end if
      end if
    end do
  end function minimal_period

  ! Trace of the 2x2 monodromy matrix DF^p(s0) in T_{s0} S^2.
  pure function monodromy_trace(s0, p, h, k) result(tr)
    real(wp), intent(in) :: s0(3), h, k
    integer, intent(in) :: p
    real(wp) :: tr
    real(wp) :: e1(3), e2(3), sp(3), w1(3), w2(3)

    call tangent_basis(s0, e1, e2)
    call kick_p_and_tangent(s0, p, h, k, sp, w1, w2)
    tr = dot_product(e1, w1) + dot_product(e2, w2)
  end function monodromy_trace

  pure function is_duplicate(s, pts, n_pts) result(dup)
    real(wp), intent(in) :: s(3), pts(3, max_pts)
    integer, intent(in) :: n_pts
    logical :: dup
    real(wp) :: d(3)
    integer :: i

    dup = .false.
    do i = 1, n_pts
      d = s - pts(:, i)
      if (sqrt(dot_product(d, d)) < dup_tol) then
        dup = .true.
        return
      end if
    end do
  end function is_duplicate

  ! Adds all p_min iterates of the periodic orbit starting at s0.
  subroutine add_orbit(s0, p_min, tr, h, k, pts, per, stab, tr_arr, n_pts)
    real(wp), intent(in) :: s0(3), tr, h, k
    integer, intent(in) :: p_min
    real(wp), intent(inout) :: pts(3, max_pts), tr_arr(max_pts)
    integer, intent(inout) :: per(max_pts), stab(max_pts), n_pts
    real(wp) :: s(3)
    integer :: j, st

    if (abs(tr) < 2.0_wp) then
      st = 1
    else
      st = 0
    end if

    s = s0
    do j = 1, p_min
      if (.not. is_duplicate(s, pts, n_pts)) then
        if (n_pts >= max_pts) return
        n_pts = n_pts + 1
        pts(:, n_pts) = s
        per(n_pts) = p_min
        stab(n_pts) = st
        tr_arr(n_pts) = tr
      end if
      s = kick(s, h, k)
    end do
  end subroutine add_orbit

end program kicked_top_bifurcation
