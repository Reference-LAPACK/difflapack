! ZHPGVX reverse_vector: eigenvalue-only VJP (zd=0); expert RANGE=A; legacy RNG flush; no STOP.
program test_zhpgvx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_packed_zp
  implicit none

  external :: zhpgvx, zhpgvx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n
  integer, parameter :: np = n * (n + 1) / 2
  integer, parameter :: itype = 1
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3

  character :: jobz, range, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, idir, it, n_checked

  integer :: info, m_ref, m_adj, m_plus, m_minus, il, iu
  logical :: suite_all, uplo_pass
  double precision :: vl, vu, abstol

  complex*16 :: ap(np), bp(np), apbar(ndir, np), bpbar(ndir, np)
  double precision :: w_ref(n), w_b(n)
  complex*16 :: z_orig(ldz, n), z_b(ldz, n)

  double precision :: wd(n), wd_mv(ndir, n)
  complex*16 :: zd(ldz, n), zd_mv(ndir, ldz, n)

  complex*16 :: ap_orig(np), bp_orig(np)
  complex*16 :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  complex*16 :: ap_dir_full(ndir, np), bp_dir_full(ndir, np)

  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)

  integer, parameter :: lwork = 10 * n * n
  integer, parameter :: lrwork = 10 * n * n
  integer, parameter :: liwork = 10 * n * n
  complex*16 :: work(lwork), workd(ndir, lwork)
  double precision :: rwork(lrwork), rworkd(lrwork)
  integer :: iwork(liwork), ifail(n)

  double precision, parameter :: h = 1.0d-5
  double precision :: vjp_ad, vjp_fd, dw
  double precision :: abs_error, abs_reference, rel_err, max_rel_err
  double precision, parameter :: fail_tol = 1.0d-3

  integer :: i, j, k
  integer :: iseed(4)
  double precision :: rval1(1), rval2(1), min_diag
  complex*16 :: b_den(n, n)

  jobz = 'V'
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  suite_all = .true.
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write (*, *) '========================================'
    write (*, *) 'Testing ZHPGVX reverse_vector UPLO=', uplo
    write (*, *) 'ndir=', ndir
    write (*, *) '========================================'

    iseed = (/999, MOD(1978+(42 + uplo_idx)*7, 4096), MOD(1630+(42 + uplo_idx)*13, 4096), 2*MOD(1749+(42 + uplo_idx)*19, 2048)+1/)

    k = 1
    if (uplo == 'U') then
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ap_orig(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.5d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bp_orig(k) = dcmplx(4.0d0 + 0.2d0 * dble(i) + 0.1d0 * rval1(1), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_orig(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.5d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.5d0)
            bp_orig(k) = (0.0d0, 0.0d0)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = j, n
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ap_orig(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.5d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bp_orig(k) = dcmplx(4.0d0 + 0.2d0 * dble(i) + 0.1d0 * rval1(1), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_orig(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.5d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.5d0)
            bp_orig(k) = (0.0d0, 0.0d0)
          end if
          k = k + 1
        end do
        call make_well_separated_packed_zp(ap_orig, n, uplo)
      end do
    end if

    ap = ap_orig
    bp = bp_orig
    work = (0.0d0, 0.0d0)
    rwork = 0.0d0
    call zhpgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m_ref, w_ref, z_orig, ldz, &
                work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': ZHPGVX primal INFO=', info
    else if (m_ref /= n) then
      write (*, *) 'SKIP UPLO=', uplo, ': primal m /= n', m_ref, n
    else if (has_tiny_eigengap_real_dp(w_ref, m_ref)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    zd = (0.0d0, 0.0d0)

    ! Legacy drew wd before building directions; consume RNG so packed tangents match.
    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
    end do

    ap_dir_full = (0.0d0, 0.0d0)
    bp_dir_full = (0.0d0, 0.0d0)
    do idir = 1, ndir
      k = 1
      if (uplo == 'U') then
        do j = 1, n
          do i = 1, j
            if (i == j) then
              call dlarnv(1, iseed, 1, rval1)
              ap_dir_full(idir, k) = dcmplx(0.1d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.0d0)
              call dlarnv(1, iseed, 1, rval1)
              bp_dir_full(idir, k) = dcmplx(0.01d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.0d0)
            else
              call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
              ap_dir_full(idir, k) = dcmplx(0.1d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.1d0 * (rval2(1) * 2.0d0 - 1.0d0))
              bp_dir_full(idir, k) = (0.0d0, 0.0d0)
            end if
            k = k + 1
          end do
        end do
      else
        do j = 1, n
          do i = j, n
            if (i == j) then
              call dlarnv(1, iseed, 1, rval1)
              ap_dir_full(idir, k) = dcmplx(0.1d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.0d0)
              call dlarnv(1, iseed, 1, rval1)
              bp_dir_full(idir, k) = dcmplx(0.01d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.0d0)
            else
              call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
              ap_dir_full(idir, k) = dcmplx(0.1d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.1d0 * (rval2(1) * 2.0d0 - 1.0d0))
              bp_dir_full(idir, k) = (0.0d0, 0.0d0)
            end if
            k = k + 1
          end do
        end do
      end if
    end do

    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
    end do

    max_rel_err = 0.0d0
    n_checked = 0
    do it = 1, n_trials
      if (it == 1) then
        do i = 1, n
          wd(i) = wd(i) * 2.0d0 - 1.0d0
        end do
      else
        do i = 1, n
          call dlarnv(1, iseed, 1, rval1)
          wd(i) = rval1(1) * 2.0d0 - 1.0d0
        end do
      end if

      ap = ap_orig
      bp = bp_orig
      workd = (0.0d0, 0.0d0)
      rworkd = 0.0d0
      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do
      call zhpgvx_bv(itype, jobz, range, uplo, n, ap, apbar, bp, bpbar, vl, vu, il, iu, abstol, m_adj, w_b, wd_mv, z_b, zd_mv, ldz, &
                    work, workd, lwork, rwork, rworkd, iwork, ifail, info, ndir)
      if (info /= 0) cycle
      if (m_adj /= n) cycle

      do idir = 1, ndir
        vjp_ad = 0.0d0
        do k = 1, np
          vjp_ad = vjp_ad + dble(dconjg(ap_dir_full(idir, k)) * apbar(idir, k)) &
               & + dble(dconjg(bp_dir_full(idir, k)) * bpbar(idir, k))
        end do

        ap_plus = ap_orig + h * ap_dir_full(idir, :)
        ap_minus = ap_orig - h * ap_dir_full(idir, :)
        bp_plus = bp_orig + h * bp_dir_full(idir, :)
        bp_minus = bp_orig - h * bp_dir_full(idir, :)

        min_diag = 1.0d30
        k = 1
        if (uplo == 'U') then
          do j = 1, n
            do i = 1, j
              if (i == j) min_diag = min(min_diag, dble(bp_plus(k)))
              k = k + 1
            end do
          end do
        else
          do j = 1, n
            do i = j, n
              if (i == j) min_diag = min(min_diag, dble(bp_plus(k)))
              k = k + 1
            end do
          end do
        end if
        if (min_diag <= 1.0d-8) cycle

        call zhpgvx(itype, jobz, range, uplo, n, ap_plus, bp_plus, vl, vu, il, iu, abstol, m_plus, w_plus, z_plus, ldz, &
                    work, rwork, iwork, ifail, info)
        if (info /= 0 .or. m_plus /= n) cycle
        call zhpgvx(itype, jobz, range, uplo, n, ap_minus, bp_minus, vl, vu, il, iu, abstol, m_minus, w_minus, z_minus, ldz, &
                    work, rwork, iwork, ifail, info)
        if (info /= 0 .or. m_minus /= n) cycle

        b_den = dense_herm_from_packed(uplo, bp_orig)
        call align_eigpairs_dp(n, ldz, z_orig, w_plus, z_plus, b_den)
        call align_eigpairs_dp(n, ldz, z_orig, w_minus, z_minus, b_den)

        vjp_fd = 0.0d0
        do i = 1, n
          dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
          vjp_fd = vjp_fd + wd(i) * dw
        end do

        if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) cycle

        abs_error = abs(vjp_fd - vjp_ad)
        abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
        rel_err = abs_error / abs_reference
        if (rel_err /= rel_err) cycle
        max_rel_err = max(max_rel_err, rel_err)
        write (*, *) '  UPLO=', uplo, ' it=', it, ' idir=', idir, ' rel_err=', rel_err
        n_checked = n_checked + 1
      end do
    end do

    write (*, *) 'UPLO=', uplo, ' max relative error =', max_rel_err, ' n_checked=', n_checked
    if (n_checked == 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': no successful FD checks'
    else if (max_rel_err > fail_tol) then
      write (*, *) 'FAIL UPLO=', uplo, ': VJP vs FD mismatch'
    else
      uplo_pass = .true.
      write (*, *) 'PASS UPLO=', uplo
    end if
    write (*, *) ''

    end if

    if (.not. uplo_pass) suite_all = .false.
  end do

  if (suite_all) then
    write (*, *) 'PASS (ZHPGVX reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (ZHPGVX reverse_vector)'
  end if

contains

  function dense_herm_from_packed(uplo_in, bp_in) result(bd)
    character, intent(in) :: uplo_in
    complex*16, intent(in) :: bp_in(np)
    complex*16 :: bd(n, n)
    integer :: ii, jj, kk

    bd = (0.0d0, 0.0d0)
    kk = 1
    if (uplo_in == 'U') then
      do jj = 1, n
        do ii = 1, jj
          bd(ii, jj) = bp_in(kk)
          bd(jj, ii) = dconjg(bp_in(kk))
          kk = kk + 1
        end do
      end do
    else
      do jj = 1, n
        do ii = jj, n
          bd(ii, jj) = bp_in(kk)
          bd(jj, ii) = dconjg(bp_in(kk))
          kk = kk + 1
        end do
      end do
    end if
  end function dense_herm_from_packed

  subroutine align_eigpairs_dp(m_in, ldz_in, z_ref, wv, zt, bden)
    integer, intent(in) :: m_in, ldz_in
    complex*16, intent(in) :: z_ref(ldz_in, m_in), bden(n, n)
    double precision, intent(inout) :: wv(m_in)
    complex*16, intent(inout) :: zt(ldz_in, m_in)
    integer :: best_perm(m_in), perm(m_in), kk
    logical :: used(m_in)
    double precision :: best_score, wtmp(m_in)
    complex*16 :: ztmp(ldz_in, m_in)

    best_score = -1.0d30
    used = .false.
    call perm_search_dp(1, m_in, ldz_in, z_ref, zt, bden, used, perm, best_perm, best_score, 0.0d0)
    do kk = 1, m_in
      wtmp(kk) = wv(best_perm(kk))
      ztmp(:, kk) = zt(:, best_perm(kk))
    end do
    wv = wtmp
    zt = ztmp
  end subroutine align_eigpairs_dp

  recursive subroutine perm_search_dp(depth, m_in, ldz_in, z_ref, z_tgt, bden, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, m_in, ldz_in
    complex*16, intent(in) :: z_ref(ldz_in, m_in), z_tgt(ldz_in, m_in), bden(n, n)
    logical, intent(inout) :: used(m_in)
    integer, intent(inout) :: perm(m_in), best_perm(m_in)
    double precision, intent(inout) :: best_score
    double precision, intent(in) :: cur_score
    integer :: jj, k1, k2
    complex*16 :: ov, tmpv
    double precision :: sco

    if (depth > m_in) then
      if (cur_score > best_score) then
        best_score = cur_score
        best_perm = perm
      end if
      return
    end if

    do jj = 1, m_in
      if (used(jj)) cycle
      ov = (0.0d0, 0.0d0)
      do k1 = 1, n
        tmpv = (0.0d0, 0.0d0)
        do k2 = 1, n
          tmpv = tmpv + bden(k1, k2) * z_tgt(k2, jj)
        end do
        ov = ov + dconjg(z_ref(k1, depth)) * tmpv
      end do
      sco = abs(ov)
      used(jj) = .true.
      perm(depth) = jj
      call perm_search_dp(depth + 1, m_in, ldz_in, z_ref, z_tgt, bden, used, perm, best_perm, best_score, cur_score + sco)
      used(jj) = .false.
    end do
  end subroutine perm_search_dp
end program test_zhpgvx_bv
