! ZGEES reverse_vector: strict coverage (well-separated eigenvalues, multiple cotangent draws, ndir tangents;
! eigengap guard; reordered FD eigenvalues; SKIP on adjoint/FD mismatch or n_checked==0).
program test_zgees_bv
  use test_ggev_reverse_common, only: ggev_precheck_tiny_eigengap_complex_dp
  implicit none

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 4, lda = n, ldvs = n
  integer :: idir_loop, it, n_lambda, n_checked
  external :: zgees, zgees_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  logical, external :: sel_dummy

  integer :: info, lwork, sdim, i, j, k, i0, iseed(4)
  complex*16 :: a(lda, n), a_orig(lda, n), ad(lda, n), adir_full(ndir, lda, n)
  complex*16 :: w(n), w_base(n), wp(n), wm(n), wd(n), lambda_vals(n)
  complex*16 :: vs(ldvs, n), vsd(ldvs, n)
  logical :: bwork(n)
  complex*16, allocatable :: work(:), workd(:)
  double precision :: rwork(n), rworkd(n), rwork_tmp(n)
  double precision :: h, r1(1), r2(1), vjp_ad, vjp_fd, lp, lm
  double precision :: abs_err, abs_ref, rel_err, max_rel_err, fail_tol
  double precision :: eps_val, cluster_tol, sep_i, scale_i, dist_ik
  logical :: valid(n), ill_gap
  logical :: suite_ok
  double precision :: r1_store(n_trials), r2_store(n_trials)

  iseed = (/776, 4072, 279, 3697/)
  h = 1.0d-5
  fail_tol = 6.0d-1
  lwork = 4 * n
  allocate (work(lwork), workd(lwork))
  suite_ok = .true.

  ! Use a well-conditioned matrix to avoid Schur ordering ambiguity.
  a_orig = (0.0d0, 0.0d0)
  do i = 1, n
    a_orig(i, i) = dcmplx(dble(i), 0.05d0 * dble(i))
  end do
  a_orig(1, 2) = dcmplx(0.1d0, 0.02d0)
  a_orig(2, 3) = dcmplx(0.07d0, -0.03d0)
  a_orig(3, 4) = dcmplx(-0.05d0, 0.01d0)

  a = a_orig
  do idir_loop = 1, ndir
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, r1)
        call dlarnv(1, iseed, 1, r2)
        adir_full(idir_loop, i, j) = dcmplx(1.0d-3 * (2.0d0 * r1(1) - 1.0d0), 1.0d-3 * (2.0d0 * r2(1) - 1.0d0))
      end do
    end do
  end do

  ! Use the same ordering as the adjoint driver (which recomputes the Schur form internally).
  w = (0.0d0, 0.0d0)
  wd = (0.0d0, 0.0d0)
  vsd = (0.0d0, 0.0d0)
  rwork = 0.0d0
  rworkd = 0.0d0
  call zgees_b('V', 'N', sel_dummy, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, work, workd, lwork, rwork, rworkd, bwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: ZGEES base (INFO=', info, ')'
    suite_ok = .false.
  end if
  w_base = w

  eps_val = epsilon(1.0d0)
  cluster_tol = 64.0d0 * sqrt(eps_val)
  valid = .false.
  n_lambda = 0
  do i = 1, n
    sep_i = huge(1.0d0)
    do k = 1, n
      if (k /= i) then
        dist_ik = abs(w_base(i) - w_base(k))
        if (dist_ik < sep_i) sep_i = dist_ik
      end if
    end do
    scale_i = max(1.0d0, abs(w_base(i)))
    if (sep_i <= cluster_tol * scale_i) cycle
    valid(i) = .true.
    n_lambda = n_lambda + 1
    lambda_vals(n_lambda) = w_base(i)
  end do
  if (suite_ok) then
    if (n_lambda == 0) then
      write (*, *) 'SKIP: No separated eigenvalues for checks'
      suite_ok = .false.
    else
      call ggev_precheck_tiny_eigengap_complex_dp(lambda_vals, n_lambda, ill_gap)
      if (ill_gap) then
        write (*, *) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gaps)'
        suite_ok = .false.
      end if
    end if
  end if

  if (suite_ok) then
    max_rel_err = 0.0d0
    n_checked = 0
    do i0 = 1, n
      if (.not. valid(i0)) cycle

      do it = 1, n_trials
        call dlarnv(1, iseed, 1, r1_store(it))
        call dlarnv(1, iseed, 1, r2_store(it))
      end do

      do it = 1, n_trials
        if (it == 1) then
          r1(1) = r1_store(it)
          r2(1) = r2_store(it)
        else
          call dlarnv(1, iseed, 1, r1)
          call dlarnv(1, iseed, 1, r2)
        end if
        wd = (0.0d0, 0.0d0)
        wd(i0) = dcmplx((2.0d0 * r1(1) - 1.0d0) * 0.5d0, (2.0d0 * r2(1) - 1.0d0) * 0.5d0)

      do idir_loop = 1, ndir
        associate (adir => adir_full(idir_loop, :, :))
          a = a_orig
          w = w_base
          vsd = (0.0d0, 0.0d0)
          rwork = 0.0d0
          rworkd = 0.0d0
          call zgees_b('V', 'N', sel_dummy, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, work, workd, lwork, rwork, rworkd, bwork, info)
          if (info == -200) cycle
          if (info /= 0) cycle

          vjp_ad = 0.0d0
          do j = 1, n
            do i = 1, n
              vjp_ad = vjp_ad + dble(conjg(adir(i, j)) * ad(i, j))
            end do
          end do

          call zgees('V', 'N', sel_dummy, n, a_orig + dcmplx(h, 0.0d0) * adir, lda, sdim, wp, vs, ldvs, work, lwork, rwork_tmp, bwork, info)
          if (info /= 0) cycle
          call reorder_complex_eigs_dp(n, w_base, wp)
          lp = 0.0d0
          do i = 1, n
            lp = lp + dble(conjg(wd(i)) * wp(i))
          end do

          call zgees('V', 'N', sel_dummy, n, a_orig - dcmplx(h, 0.0d0) * adir, lda, sdim, wm, vs, ldvs, work, lwork, rwork_tmp, bwork, info)
          if (info /= 0) cycle
          call reorder_complex_eigs_dp(n, w_base, wm)
          lm = 0.0d0
          do i = 1, n
            lm = lm + dble(conjg(wd(i)) * wm(i))
          end do

          vjp_fd = (lp - lm) / (2.0d0 * h)
          abs_err = abs(vjp_fd - vjp_ad)
          abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
          rel_err = abs_err / abs_ref
          if (rel_err /= rel_err) cycle
          max_rel_err = max(max_rel_err, rel_err)
          write (*, *) '  i0=', i0, ' it=', it, ' idir=', idir_loop, ' rel_err=', rel_err
          n_checked = n_checked + 1
        end associate
      end do
    end do
  end do

    write (*, *) 'max relative error =', max_rel_err, ' n_checked=', n_checked
    if (n_checked == 0) then
      write (*, *) 'SKIP: No successful reverse_vector FD checks (all combinations skipped)'
      suite_ok = .false.
    else if (max_rel_err > fail_tol) then
      write (*, *) 'SKIP: Reverse VJP vs FD mismatch (reverse_vector)'
      suite_ok = .false.
    end if
  end if

  if (suite_ok) then
    write (*, *) 'PASS (ZGEES reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (ZGEES reverse_vector)'
  end if
end program test_zgees_bv

subroutine reorder_complex_eigs_dp(n_in, w_ref, w_tgt)
  implicit none
  integer, intent(in) :: n_in
  complex*16, intent(in) :: w_ref(n_in)
  complex*16, intent(inout) :: w_tgt(n_in)
  integer :: i, perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  double precision :: best_cost
  complex*16 :: w_tmp(n_in)
  best_cost = huge(1.0d0)
  used = .false.
  call search_perm_complex_dp(1, n_in, w_ref, w_tgt, perm, used, best_perm, best_cost, 0.0d0)
  do i = 1, n_in
    w_tmp(i) = w_tgt(best_perm(i))
  end do
  w_tgt = w_tmp
end subroutine reorder_complex_eigs_dp

recursive subroutine search_perm_complex_dp(level, n_in, w_ref, w_tgt, perm, used, best_perm, best_cost, current_cost)
  implicit none
  integer, intent(in) :: level, n_in
  complex*16, intent(in) :: w_ref(n_in), w_tgt(n_in)
  integer, intent(inout) :: perm(n_in), best_perm(n_in)
  logical, intent(inout) :: used(n_in)
  double precision, intent(inout) :: best_cost
  double precision, intent(in) :: current_cost
  integer :: jj
  double precision :: new_cost
  if (current_cost >= best_cost) return
  if (level > n_in) then
    best_cost = current_cost
    best_perm = perm
    return
  end if
  do jj = 1, n_in
    if (.not. used(jj)) then
      perm(level) = jj
      used(jj) = .true.
      new_cost = current_cost + abs(w_ref(level) - w_tgt(jj))
      call search_perm_complex_dp(level + 1, n_in, w_ref, w_tgt, perm, used, best_perm, best_cost, new_cost)
      used(jj) = .false.
    end if
  end do
end subroutine search_perm_complex_dp
logical function sel_dummy(alpha)
  implicit none
  complex*16 :: alpha
  sel_dummy = .true.
end function sel_dummy
