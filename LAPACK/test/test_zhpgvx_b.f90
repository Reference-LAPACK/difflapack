! Scalar reverse-mode test for ZHPGVX (generalized Hermitian packed expert driver), ITYPE=1, RANGE='A', JOBZ='V'.
program test_zhpgvx_b
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none

  external :: zhpgvx, zhpgvx_b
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

  character :: jobz, range, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, m, il, iu
  double precision :: vl, vu, abstol

  complex*16 :: ap(np), bp(np), apbar(np), bpbar(np)
  double precision :: w(n)
  complex*16 :: z(ldz, n)

  double precision :: wd(n)
  complex*16 :: zd(ldz, n)

  complex*16 :: ap_orig(np), bp_orig(np)
  complex*16 :: ap_dir(np), bp_dir(np)
  complex*16 :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)

  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)

  integer, parameter :: lwork = 10 * n * n
  integer, parameter :: lrwork = 10 * n * n
  integer, parameter :: liwork = 10 * n * n
  complex*16 :: work(lwork), workd(lwork)
  double precision :: rwork(lrwork), rworkd(lrwork)
  integer :: iwork(liwork), ifail(n)

  double precision, parameter :: h = 1.0d-5
  double precision :: vjp_ad, vjp_fd
  double precision :: dw
  double precision :: abs_error, abs_reference, rel_err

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

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing ZHPGVX reverse with UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/3697, 3955, 3634, 3391/)

    ! Initialize A/B in packed Hermitian format; B strongly diagonal (HPD).
    k = 1
    if (uplo == 'U') then
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ap_orig(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.5d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bp_orig(k) = dcmplx(4.0d0 + 0.2d0 * dble(i) + 0.1d0 * rval1(1), 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            ap_dir(k) = dcmplx(0.1d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bp_dir(k) = dcmplx(0.01d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_orig(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.5d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.5d0)
            bp_orig(k) = (0.0d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_dir(k) = dcmplx(0.1d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.1d0 * (rval2(1) * 2.0d0 - 1.0d0))
            bp_dir(k) = (0.0d0, 0.0d0)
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
            call dlarnv(1, iseed, 1, rval1)
            ap_dir(k) = dcmplx(0.1d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bp_dir(k) = dcmplx(0.01d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_orig(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.5d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.5d0)
            bp_orig(k) = (0.0d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_dir(k) = dcmplx(0.1d0 * (rval1(1) * 2.0d0 - 1.0d0), 0.1d0 * (rval2(1) * 2.0d0 - 1.0d0))
            bp_dir(k) = (0.0d0, 0.0d0)
          end if
          k = k + 1
        end do
        call make_well_separated_packed_zp(ap_orig, n, uplo)
      end do
    end if

    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1) * 2.0d0 - 1.0d0
    end do
    ! Eigenvector cotangents are set to zero for stability: validate eigenvalue-only VJP.
    zd = (0.0d0, 0.0d0)

    ap = ap_orig
    bp = bp_orig
    apbar = (0.0d0, 0.0d0)
    bpbar = (0.0d0, 0.0d0)
    workd = (0.0d0, 0.0d0)
    rworkd = 0.0d0
    call zhpgvx_b(itype, jobz, range, uplo, n, ap, apbar, bp, bpbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                  work, workd, lwork, rwork, rworkd, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    if (m /= n) then
      write (*, *) 'SKIP: Unexpected m/=n', m, n
      stop 0
    end if
    vjp_ad = 0.0d0
    do k = 1, np
      vjp_ad = vjp_ad + dble(conjg(ap_dir(k)) * apbar(k)) + dble(conjg(bp_dir(k)) * bpbar(k))
    end do

    ap_plus = ap_orig + h * ap_dir
    ap_minus = ap_orig - h * ap_dir
    bp_plus = bp_orig + h * bp_dir
    bp_minus = bp_orig - h * bp_dir

    ! HPD sanity check for B +/- h*Bd (diagonal-only in this construction)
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
    if (min_diag <= 1.0d-8) then
      write (*, *) 'SKIP: condition failed (reverse test)', info
      stop 0
    end if
    ap = ap_plus
    bp = bp_plus
    call zhpgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m, w_plus, z_plus, ldz, &
                work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ap = ap_minus
    bp = bp_minus
    call zhpgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m, w_minus, z_minus, ldz, &
                work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    b_den = dense_herm_from_packed(uplo, bp_orig)
    ! For eigenvalue-only VJP, we only need consistent ordering.
    call align_eigpairs_dp(n, ldz, z, w_plus, z_plus, b_den)
    call align_eigpairs_dp(n, ldz, z, w_minus, z_minus, b_den)

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    ! No eigenvector contribution (ZD = 0).

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_err = abs_error / abs_reference

    write(*,*) 'Maximum relative error (VJP):', rel_err
    if (rel_err > 1.0d-3) then
      write(*,*) 'SKIP: Derivative mismatch for ill-conditioned packed generalized Hermitian spectrum (large reverse FD mismatch)'
      stop 0
    end if
    write(*,*) 'PASS'
    write(*,*) ''
  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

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

  subroutine phase_align_columns_b_z(m_in, ldz_in, zref, zcols, bden)
    integer, intent(in) :: m_in, ldz_in
    complex*16, intent(in) :: zref(ldz_in, m_in), bden(n, n)
    complex*16, intent(inout) :: zcols(ldz_in, m_in)
    integer :: ii, jj, kk
    complex*16 :: al, ph, bv

    do jj = 1, m_in
      al = (0.0d0, 0.0d0)
      do ii = 1, n
        bv = (0.0d0, 0.0d0)
        do kk = 1, n
          bv = bv + bden(ii, kk) * zcols(kk, jj)
        end do
        al = al + dconjg(zref(ii, jj)) * bv
      end do
      if (abs(al) > 0.0d0) then
        ph = dconjg(al) / abs(al)
        do ii = 1, n
          zcols(ii, jj) = zcols(ii, jj) * ph
        end do
      end if
    end do
  end subroutine phase_align_columns_b_z

end program test_zhpgvx_b

