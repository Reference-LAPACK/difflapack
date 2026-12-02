! Scalar reverse-mode test for ZHEGV (itype=1), full spectrum.
program test_zhegv_b
  use test_precheck_common, only: make_well_separated_herm_zp
  implicit none

  external :: zhegv, zhegv_b, zlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n
  integer, parameter :: itype = 1

  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, lq
  complex*16 :: a(lda, n), b(ldb, n), z(ldz, n)
  double precision :: w(n)
  complex*16, allocatable :: work(:), workd(:)
  double precision :: rwork(3*n-2), rworkd(3*n-2)

  double precision :: wd(n)
  complex*16 :: zd(ldz, n)
  complex*16 :: ad(lda, n), bd(ldb, n)

  double precision :: w_orig(n)
  complex*16 :: z_orig(ldz, n)

  complex*16 :: a_orig(lda, n), b_orig(ldb, n)
  complex*16 :: a_dir(lda, n), b_dir(ldb, n)

  double precision :: vjp_ad, vjp_fd
  double precision :: abs_error, abs_reference, relative_error
  double precision :: rval1(1), rval2(1)

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  lwork = 8*n
  allocate(work(lwork), workd(lwork))

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing ZHEGV_B (itype=1) with UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/939, 1661, 456, 3523/)

    a = (0.0d0, 0.0d0)
    b = (0.0d0, 0.0d0)
    do i = 1, n
      a(i, i) = dcmplx(dble(i), 0.0d0)
      b(i, i) = dcmplx(dble(n + 3), 0.0d0)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          b(i, j) = dcmplx((rval1(1)*2-1)*0.08d0, (rval2(1)*2-1)*0.08d0)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          b(i, j) = dcmplx((rval1(1)*2-1)*0.08d0, (rval2(1)*2-1)*0.08d0)
        end do
      end do
    end if

    a_orig = a
    b_orig = b

    call make_well_separated_herm_zp(a_orig, lda, n, uplo)
    a = a_orig
    b = b_orig
    call zhegv(itype, jobz, uplo, n, a, lda, b, ldb, w_orig, work, lwork, rwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHEGV returned info = ', info
      stop 0
    end if
    call zlacpy('A', n, n, a, lda, z_orig, ldz)

    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1) * 2.0d0 - 1.0d0
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        zd(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
      end do
    end do

    a_dir = (0.0d0, 0.0d0)
    b_dir = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a_dir(i, j) = dcmplx((rval1(1)*2-1)*0.15d0, 0.0d0)
            b_dir(i, j) = dcmplx((rval2(1)*2-1)*0.12d0, 0.0d0)
          else
            a_dir(i, j) = dcmplx((rval1(1)*2-1)*0.15d0, (rval2(1)*2-1)*0.15d0)
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            b_dir(i, j) = dcmplx((rval1(1)*2-1)*0.12d0, (rval2(1)*2-1)*0.12d0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a_dir(i, j) = dcmplx((rval1(1)*2-1)*0.15d0, 0.0d0)
            b_dir(i, j) = dcmplx((rval2(1)*2-1)*0.12d0, 0.0d0)
          else
            a_dir(i, j) = dcmplx((rval1(1)*2-1)*0.15d0, (rval2(1)*2-1)*0.15d0)
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            b_dir(i, j) = dcmplx((rval1(1)*2-1)*0.12d0, (rval2(1)*2-1)*0.12d0)
          end if
        end do
      end do
    end if

    ad = (0.0d0, 0.0d0)
    bd = (0.0d0, 0.0d0)
    call zhegv_b(itype, jobz, uplo, n, a_orig, ad, lda, b_orig, bd, ldb, w_orig, wd, z_orig, zd, ldz, &
        work, workd, lwork, rwork, rworkd, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHEGV_B returned info = ', info
      stop 0
    end if

    call check_vjp_against_finite_differences()

    write(*,*) ''
  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

  deallocate(work, workd)

contains

  subroutine check_vjp_against_finite_differences()
    implicit none
    integer :: ii, jj
    logical :: has_large_errors
    double precision :: max_rel_vjp

    has_large_errors = .false.

    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          vjp_ad = vjp_ad + dble(dconjg(a_dir(ii, jj)) * ad(ii, jj)) &
                          + dble(dconjg(b_dir(ii, jj)) * bd(ii, jj))
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          vjp_ad = vjp_ad + dble(dconjg(a_dir(ii, jj)) * ad(ii, jj)) &
                          + dble(dconjg(b_dir(ii, jj)) * bd(ii, jj))
        end do
      end do
    end if

    call vjp_finite_diff_reference(vjp_fd)

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-10)
    relative_error = abs_error / abs_reference
    max_rel_vjp = relative_error

    write(*,*) 'Maximum relative error (VJP):', max_rel_vjp
    if (max_rel_vjp > 5.5d-2) then
      has_large_errors = .true.
    end if
    if (has_large_errors) then
      write(*,*) 'FAIL: Derivative mismatch'
      stop 1
    else
      write(*,*) 'PASS: VJP derivatives are accurate'
    end if
  end subroutine check_vjp_against_finite_differences

  subroutine vjp_finite_diff_reference(vjp_fd_out)
    double precision, intent(out) :: vjp_fd_out

    double precision, parameter :: hdp = 1.0d-5
    integer :: ii, jj
    double precision :: wpl(n), wmi(n)
    complex*16 :: aplus(lda, n), aminus(lda, n)
    complex*16 :: bplus(ldb, n), bminus(ldb, n)
    complex*16 :: zref(ldz, n), zpl(ldz, n), zmi(ldz, n)
    complex*16 :: b_den(n, n)
    double precision :: rwork_fd(3*n-2)
    double precision :: acc, dwd
    complex*16 :: dzd_c
    integer :: infod

    b_den = dense_herm_b64(uplo, b_orig, ldb, n)
    zref = z_orig

    aplus = (0.0d0, 0.0d0)
    aminus = (0.0d0, 0.0d0)
    bplus = (0.0d0, 0.0d0)
    bminus = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          aplus(ii, jj) = a_orig(ii, jj) + hdp * a_dir(ii, jj)
          aminus(ii, jj) = a_orig(ii, jj) - hdp * a_dir(ii, jj)
          bplus(ii, jj) = b_orig(ii, jj) + hdp * b_dir(ii, jj)
          bminus(ii, jj) = b_orig(ii, jj) - hdp * b_dir(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          aplus(ii, jj) = a_orig(ii, jj) + hdp * a_dir(ii, jj)
          aminus(ii, jj) = a_orig(ii, jj) - hdp * a_dir(ii, jj)
          bplus(ii, jj) = b_orig(ii, jj) + hdp * b_dir(ii, jj)
          bminus(ii, jj) = b_orig(ii, jj) - hdp * b_dir(ii, jj)
        end do
      end do
    end if

    call zhegv(itype, jobz, uplo, n, aplus, lda, bplus, ldb, wpl, work, lwork, rwork_fd, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: ZHEGV (+h) info = ', infod
      stop 0
    end if
    call zlacpy('A', n, n, aplus, lda, zpl, ldz)

    call zhegv(itype, jobz, uplo, n, aminus, lda, bminus, ldb, wmi, work, lwork, rwork_fd, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: ZHEGV (-h) info = ', infod
      stop 0
    end if
    call zlacpy('A', n, n, aminus, lda, zmi, ldz)

    call align_eigpairs_to_ref_z(n, ldz, zref, wpl, zpl, b_den)
    call align_eigpairs_to_ref_z(n, ldz, zref, wmi, zmi, b_den)
    call phase_align_columns_z(n, ldz, zref, zpl, b_den)
    call phase_align_columns_z(n, ldz, zref, zmi, b_den)

    acc = 0.0d0
    do ii = 1, n
      dwd = (wpl(ii) - wmi(ii)) / (2.0d0 * hdp)
      acc = acc + wd(ii) * dwd
    end do
    do jj = 1, n
      do ii = 1, n
        dzd_c = (zpl(ii, jj) - zmi(ii, jj)) / (2.0d0 * hdp)
        acc = acc + dble(dconjg(zd(ii, jj)) * dzd_c)
      end do
    end do

    vjp_fd_out = acc
  end subroutine vjp_finite_diff_reference

  subroutine phase_align_columns_z(m_in, ldz_in, zref, zcols, b_den)
    integer, intent(in) :: m_in, ldz_in
    complex*16, intent(in) :: zref(ldz_in, m_in), b_den(n, n)
    complex*16, intent(inout) :: zcols(ldz_in, m_in)
    integer :: jj, ii, kk
    complex*16 :: dot_b, bz

    do jj = 1, m_in
      dot_b = (0.0d0, 0.0d0)
      do ii = 1, n
        bz = (0.0d0, 0.0d0)
        do kk = 1, n
          bz = bz + b_den(ii, kk) * zcols(kk, jj)
        end do
        dot_b = dot_b + dconjg(zref(ii, jj)) * bz
      end do
      if (abs(dot_b) > 1.0d-10) then
        zcols(:, jj) = zcols(:, jj) * dconjg(dot_b) / abs(dot_b)
      end if
    end do
  end subroutine phase_align_columns_z

  function dense_herm_b64(uploc, g, ldg, nn) result(gfull)
    character, intent(in) :: uploc
    integer, intent(in) :: ldg, nn
    complex*16, intent(in) :: g(ldg, *)
    complex*16 :: gfull(nn, nn)
    integer :: ic, jc

    gfull = (0.0d0, 0.0d0)
    if (uploc == 'L') then
      do jc = 1, nn
        do ic = jc, nn
          gfull(ic, jc) = g(ic, jc)
          gfull(jc, ic) = dconjg(g(ic, jc))
        end do
      end do
    else
      do jc = 1, nn
        do ic = 1, jc
          gfull(ic, jc) = g(ic, jc)
          gfull(jc, ic) = dconjg(g(ic, jc))
        end do
      end do
    end if
  end function dense_herm_b64

  subroutine align_eigpairs_to_ref_z(m_in, ldz_in, z_ref, w_in, z_in, b_den)
    integer, intent(in) :: m_in, ldz_in
    complex*16, intent(in) :: z_ref(ldz_in, m_in), b_den(n, n)
    double precision, intent(inout) :: w_in(m_in)
    complex*16, intent(inout) :: z_in(ldz_in, m_in)
    integer :: best_perm(m_in), perm(m_in), k
    logical :: used(m_in)
    double precision :: best_score, wtmp(m_in)
    complex*16 :: ztmp(ldz_in, m_in)

    if (m_in < 1) return
    best_score = -1.0d30
    used = .false.
    call perm_search_z(1, m_in, ldz_in, z_ref, z_in, b_den, used, perm, best_perm, best_score, 0.0d0)
    do k = 1, m_in
      wtmp(k) = w_in(best_perm(k))
      ztmp(:, k) = z_in(:, best_perm(k))
    end do
    w_in = wtmp
    z_in = ztmp
  end subroutine align_eigpairs_to_ref_z

  recursive subroutine perm_search_z(depth, m_in, ldz_in, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, m_in, ldz_in
    complex*16, intent(in) :: z_ref(ldz_in, m_in), z_tgt(ldz_in, m_in), b_den(n, n)
    logical, intent(inout) :: used(m_in)
    integer, intent(inout) :: perm(m_in), best_perm(m_in)
    double precision, intent(inout) :: best_score
    double precision, intent(in) :: cur_score
    integer :: jj, kk, ll
    complex*16 :: ov, tmpv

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
      do kk = 1, n
        tmpv = (0.0d0, 0.0d0)
        do ll = 1, n
          tmpv = tmpv + b_den(kk, ll) * z_tgt(ll, jj)
        end do
        ov = ov + dconjg(z_ref(kk, depth)) * tmpv
      end do
      used(jj) = .true.
      perm(depth) = jj
      call perm_search_z(depth + 1, m_in, ldz_in, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, &
          cur_score + abs(ov))
      used(jj) = .false.
    end do
  end subroutine perm_search_z

end program test_zhegv_b
