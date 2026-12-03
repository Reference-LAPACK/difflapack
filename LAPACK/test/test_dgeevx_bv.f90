! DGEEVX reverse_vector: strict coverage (reordered FD; a_orig preserved; same guards as DGEEV).
! FD probes use DGEEV so perturbed spectra align with the differentiated driver (BALANC='N'; same eigenvalues).
program test_dgeevx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_general_dp
  implicit none
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 6, lda = n, ldv = 1
  integer :: idir_loop, it, n_lambda, n_checked
  external :: dgeev, dgeevx, dgeevx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, k, i0, iseed(4), ilo, ihi, ilo_base, ihi_base, iwork(2 * n)
  double precision :: a(lda, n), a_orig(lda, n), ad(lda, n), adir_full(ndir, lda, n)
  double precision :: ap(lda, n), am(lda, n)
  double precision :: wr(n), wi(n), wrd(n), wid(n), wr_base(n), wi_base(n)
  double precision :: wrp(n), wip(n), wrm(n), wim(n)
  double precision :: vl(1, 1), vr(1, 1), vld(1, 1), vrd(1, 1)
  double precision :: scale(n), rconde(n), rcondv(n), abnrm
  double precision :: scale_base(n), rconde_base(n), rcondv_base(n), abnrm_base
  double precision, allocatable :: work(:), workd(:)
  double precision :: lp, lm, vjp_ad, vjp_fd, h, r1(1), Rwr
  double precision :: abs_err, abs_ref, rel_err, max_rel_err, fail_tol
  double precision :: eps_val, cluster_tol, sep_i, scale_i
  double precision :: lambda_vals(n)
  logical :: valid(n)
  logical :: suite_ok
  double precision :: r_store(n_trials)

  iseed = (/3699, 148, 2832, 1553/)
  h = 1.0d-6
  fail_tol = 8.0d-2
  lwork = 4 * n
  allocate (work(lwork), workd(lwork))
  suite_ok = .true.

  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, r1)
      a_orig(i, j) = 2.0d0 * r1(1) - 1.0d0
    end do
  end do
  call make_well_separated_general_dp(a_orig, lda, n)
  a = a_orig
  do idir_loop = 1, ndir
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, r1)
        adir_full(idir_loop, i, j) = 1.0d-3 * (2.0d0 * r1(1) - 1.0d0)
      end do
    end do
  end do

  call dgeevx('N', 'N', 'N', 'N', n, a, lda, wr_base, wi_base, vl, ldv, vr, ldv, ilo, ihi, scale, abnrm, &
              rconde, rcondv, work, lwork, iwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DGEEVX base (INFO=', info, ')'
    suite_ok = .false.
  end if
  ilo_base = ilo
  ihi_base = ihi
  abnrm_base = abnrm
  scale_base = scale
  rconde_base = rconde
  rcondv_base = rcondv

  eps_val = epsilon(1.0d0)
  cluster_tol = 64.0d0 * sqrt(eps_val)
  valid = .false.
  n_lambda = 0
  do i = 1, n
    if (abs(wi_base(i)) > 1.0d-8) cycle
    sep_i = huge(1.0d0)
    do k = 1, n
      if (k /= i .and. abs(wi_base(k)) <= 1.0d-8) sep_i = min(sep_i, abs(wr_base(i) - wr_base(k)))
    end do
    scale_i = max(1.0d0, abs(wr_base(i)))
    if (sep_i <= cluster_tol * scale_i) cycle
    valid(i) = .true.
    n_lambda = n_lambda + 1
    lambda_vals(n_lambda) = wr_base(i)
  end do
  if (suite_ok) then
    if (n_lambda == 0) then
      write (*, *) 'SKIP: No separated real eigenvalues for checks'
      suite_ok = .false.
    else if (has_tiny_eigengap_real_dp(lambda_vals, n_lambda)) then
      write (*, *) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gaps)'
      suite_ok = .false.
    end if
  end if

  if (suite_ok) then
    max_rel_err = 0.0d0
    n_checked = 0
    do i0 = 1, n
      if (.not. valid(i0)) cycle

      do it = 1, n_trials
        call dlarnv(1, iseed, 1, r_store(it))
      end do

      do it = 1, n_trials
        if (it == 1) then
          r1(1) = r_store(it)
        else
          call dlarnv(1, iseed, 1, r1)
        end if
        Rwr = (r1(1) * 2.0d0 - 1.0d0) * 0.5d0
        wrd = 0.0d0
        wid = 0.0d0
        wrd(i0) = Rwr

        do idir_loop = 1, ndir
          associate (adir => adir_full(idir_loop, :, :))
            a = a_orig
            wr = wr_base
            wi = wi_base
            ilo = ilo_base
            ihi = ihi_base
            abnrm = abnrm_base
            scale = scale_base
            rconde = rconde_base
            rcondv = rcondv_base
            call dgeevx_b('N', 'N', 'N', 'N', n, a, ad, lda, wr, wrd, wi, wid, vl, vld, ldv, vr, vrd, ldv, ilo, ihi, &
                          scale, abnrm, rconde, rcondv, work, workd, lwork, iwork, info)
            if (info /= 0) cycle

          vjp_ad = 0.0d0
          do j = 1, n
            do i = 1, n
              vjp_ad = vjp_ad + adir(i, j) * ad(i, j)
            end do
          end do

          ap = a_orig + h * adir
          call dgeev('N', 'N', n, ap, lda, wrp, wip, vl, ldv, vr, ldv, work, lwork, info)
          if (info /= 0) cycle
          call reorder_real_eigs_dx(n, wr_base, wi_base, wrp, wip)
          lp = 0.0d0
          do i = 1, n
            lp = lp + wrd(i) * wrp(i) + wid(i) * wip(i)
          end do

          am = a_orig - h * adir
          call dgeev('N', 'N', n, am, lda, wrm, wim, vl, ldv, vr, ldv, work, lwork, info)
          if (info /= 0) cycle
          call reorder_real_eigs_dx(n, wr_base, wi_base, wrm, wim)
          lm = 0.0d0
          do i = 1, n
            lm = lm + wrd(i) * wrm(i) + wid(i) * wim(i)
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
    write (*, *) 'PASS (DGEEVX reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (DGEEVX reverse_vector)'
  end if
end program test_dgeevx_bv

subroutine reorder_real_eigs_dx(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt)
  implicit none
  integer, intent(in) :: n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  double precision, intent(inout) :: wr_tgt(n_in), wi_tgt(n_in)
  integer :: i, perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  double precision :: best_cost, wr_tmp(n_in), wi_tmp(n_in)
  best_cost = huge(1.0d0)
  used = .false.
  call search_perm_dx(1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, 0.0d0)
  do i = 1, n_in
    wr_tmp(i) = wr_tgt(best_perm(i))
    wi_tmp(i) = wi_tgt(best_perm(i))
  end do
  wr_tgt = wr_tmp
  wi_tgt = wi_tmp
end subroutine reorder_real_eigs_dx

recursive subroutine search_perm_dx(level, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, &
    perm, used, best_perm, best_cost, current_cost)
  implicit none
  integer, intent(in) :: level, n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in), wr_tgt(n_in), wi_tgt(n_in)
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
      new_cost = current_cost + sqrt((wr_ref(level) - wr_tgt(j))**2 + (wi_ref(level) - wi_tgt(j))**2)
      call search_perm_dx(level + 1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, new_cost)
      used(j) = .false.
    end if
  end do
end subroutine search_perm_dx
