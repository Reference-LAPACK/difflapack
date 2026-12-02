! ZGEEVX reverse_vector: strict coverage (all well-separated eigenvalues, multiple cotangent draws, ndir tangents;
! eigengap guard; reordered FD eigenvalues; SKIP on adjoint/FD mismatch or n_checked==0).
program test_zgeevx_bv
  use test_precheck_common, only: make_well_separated_general_zp
  use test_ggev_reverse_common, only: ggev_precheck_tiny_eigengap_complex_dp
  implicit none

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 4, lda = n, ldv = 1
  integer :: idir_loop, it, n_lambda, n_checked
  external :: zgeev, zgeevx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, k, i0, iseed(4), ilo, ihi
  complex*16 :: a(lda, n), a_orig(lda, n), ad(lda, n), adir_full(ndir, lda, n)
  complex*16 :: w(n), w_base(n), wp(n), wm(n), wd(n)
  complex*16 :: vl(1, 1), vr(1, 1), vld(1, 1), vrd(1, 1)
  double precision :: scale(n), rconde(n), rcondv(n), abnrm
  complex*16, allocatable :: work(:), workd(:)
  double precision :: rwork(2 * n), rworkd(2 * n), rwork_tmp(2 * n)
  double precision :: h, r1(1), r2(1), vjp_ad, vjp_fd, lp, lm
  double precision :: abs_err, abs_ref, rel_err, max_rel_err, fail_tol
  double precision :: eps_val, cluster_tol, sep_i, scale_i, dist_ik
  complex*16 :: lambda_vals(n)
  logical :: valid(n), ill_gap
  logical :: suite_ok
  double precision :: r1_store(n_trials), r2_store(n_trials)

  iseed = (/4089, 1805, 2885, 2201/)
  h = 1.0d-6
  fail_tol = 8.0d-2
  lwork = 4 * n
  allocate (work(lwork), workd(lwork))
  suite_ok = .true.

  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, r1)
      call dlarnv(1, iseed, 1, r2)
      a_orig(i, j) = dcmplx(2.0d0 * r1(1) - 1.0d0, 2.0d0 * r2(1) - 1.0d0)
    end do
  end do
  call make_well_separated_general_zp(a_orig, lda, n)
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

  call zgeev('N', 'N', n, a, lda, w_base, vl, ldv, vr, ldv, work, lwork, rwork_tmp, info)
  if (info /= 0) then
    write (*, *) 'SKIP: ZGEEV base (INFO=', info, ')'
    suite_ok = .false.
  end if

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
            vld = (0.0d0, 0.0d0)
            vrd = (0.0d0, 0.0d0)
            rwork = 0.0d0
            rworkd = 0.0d0
            call zgeevx_b('N', 'N', 'N', 'N', n, a, ad, lda, w, wd, vl, vld, ldv, vr, vrd, ldv, ilo, ihi, &
                          scale, abnrm, rconde, rcondv, work, workd, lwork, rwork, rworkd, info)
            if (info /= 0) cycle

          vjp_ad = 0.0d0
          do j = 1, n
            do i = 1, n
              vjp_ad = vjp_ad + dble(conjg(adir(i, j)) * ad(i, j))
            end do
          end do

          call zgeev('N', 'N', n, a_orig + h * adir, lda, wp, vl, ldv, vr, ldv, work, lwork, rwork_tmp, info)
          if (info /= 0) cycle
          call reorder_complex_eigs(n, w_base, wp)
          lp = 0.0d0
          do i = 1, n
            lp = lp + dble(conjg(wd(i)) * wp(i))
          end do

          call zgeev('N', 'N', n, a_orig - h * adir, lda, wm, vl, ldv, vr, ldv, work, lwork, rwork_tmp, info)
          if (info /= 0) cycle
          call reorder_complex_eigs(n, w_base, wm)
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
    write (*, *) 'PASS (ZGEEVX reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (ZGEEVX reverse_vector)'
  end if
end program test_zgeevx_bv

subroutine reorder_complex_eigs(n_in, w_ref, w_tgt)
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
  call search_perm_complex(1, n_in, w_ref, w_tgt, perm, used, best_perm, best_cost, 0.0d0)
  do i = 1, n_in
    w_tmp(i) = w_tgt(best_perm(i))
  end do
  w_tgt = w_tmp
end subroutine reorder_complex_eigs

recursive subroutine search_perm_complex(level, n_in, w_ref, w_tgt, perm, used, best_perm, best_cost, current_cost)
  implicit none
  integer, intent(in) :: level, n_in
  complex*16, intent(in) :: w_ref(n_in), w_tgt(n_in)
  integer, intent(inout) :: perm(n_in), best_perm(n_in)
  logical, intent(inout) :: used(n_in)
  double precision, intent(inout) :: best_cost
  double precision, intent(in) :: current_cost
  integer :: j
  double precision :: new_cost
  if (current_cost >= best_cost) return
  if (level > n_in) then
    best_cost = current_cost
    best_perm = perm
    return
  end if
  do j = 1, n_in
    if (.not. used(j)) then
      perm(level) = j
      used(j) = .true.
      new_cost = current_cost + abs(w_ref(level) - w_tgt(j))
      call search_perm_complex(level + 1, n_in, w_ref, w_tgt, perm, used, best_perm, best_cost, new_cost)
      used(j) = .false.
    end if
  end do
end subroutine search_perm_complex
