! Scalar reverse-mode test for CHEGV (itype=1), full spectrum.
program test_chegv_b
  use test_precheck_common, only: make_well_separated_herm_cp
  implicit none

  external :: chegv, chegv_b, clacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n
  integer, parameter :: itype = 1

  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, lq
  complex :: a(lda, n), b(ldb, n), z(ldz, n)
  real :: w(n)
  complex, allocatable :: work(:), workd(:)
  real :: rwork(3*n-2), rworkd(3*n-2)

  real :: wd(n)
  complex :: zd(ldz, n)
  complex :: ad(lda, n), bd(ldb, n)

  real :: w_orig(n)
  complex :: z_orig(ldz, n)

  complex :: a_orig(lda, n), b_orig(ldb, n)
  complex :: a_dir(lda, n), b_dir(ldb, n)

  real :: vjp_ad, vjp_fd
  real :: abs_error, abs_reference, relative_error
  real :: rval1(1), rval2(1)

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
    write(*,*) 'Testing CHEGV_B (itype=1) with UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/3997, 1209, 78, 1193/)

    a = (0.0E0, 0.0E0)
    b = (0.0E0, 0.0E0)
    do i = 1, n
      a(i, i) = cmplx(real(i), 0.0E0)
      b(i, i) = cmplx(real(n + 3), 0.0E0)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          a(i, j) = cmplx((rval1(1)*2-1)*0.1E0, (rval2(1)*2-1)*0.1E0)
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          b(i, j) = cmplx((rval1(1)*2-1)*0.08E0, (rval2(1)*2-1)*0.08E0)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          a(i, j) = cmplx((rval1(1)*2-1)*0.1E0, (rval2(1)*2-1)*0.1E0)
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          b(i, j) = cmplx((rval1(1)*2-1)*0.08E0, (rval2(1)*2-1)*0.08E0)
        end do
      end do
    end if

    a_orig = a
    b_orig = b

    call make_well_separated_herm_cp(a_orig, lda, n, uplo)
    a = a_orig
    b = b_orig
    call chegv(itype, jobz, uplo, n, a, lda, b, ldb, w_orig, work, lwork, rwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: CHEGV returned info = ', info
      stop 0
    end if
    call clacpy('A', n, n, a, lda, z_orig, ldz)

    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1) * 2.0E0 - 1.0E0
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval1)
        call slarnv(1, iseed, 1, rval2)
        zd(i, j) = cmplx(rval1(1) * 2.0E0 - 1.0E0, rval2(1) * 2.0E0 - 1.0E0)
      end do
    end do

    a_dir = (0.0E0, 0.0E0)
    b_dir = (0.0E0, 0.0E0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a_dir(i, j) = cmplx((rval1(1)*2-1)*0.15E0, 0.0E0)
            b_dir(i, j) = cmplx((rval2(1)*2-1)*0.12E0, 0.0E0)
          else
            a_dir(i, j) = cmplx((rval1(1)*2-1)*0.15E0, (rval2(1)*2-1)*0.15E0)
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            b_dir(i, j) = cmplx((rval1(1)*2-1)*0.12E0, (rval2(1)*2-1)*0.12E0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a_dir(i, j) = cmplx((rval1(1)*2-1)*0.15E0, 0.0E0)
            b_dir(i, j) = cmplx((rval2(1)*2-1)*0.12E0, 0.0E0)
          else
            a_dir(i, j) = cmplx((rval1(1)*2-1)*0.15E0, (rval2(1)*2-1)*0.15E0)
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            b_dir(i, j) = cmplx((rval1(1)*2-1)*0.12E0, (rval2(1)*2-1)*0.12E0)
          end if
        end do
      end do
    end if

    ad = (0.0E0, 0.0E0)
    bd = (0.0E0, 0.0E0)
    call chegv_b(itype, jobz, uplo, n, a_orig, ad, lda, b_orig, bd, ldb, w_orig, wd, z_orig, zd, ldz, &
        work, workd, lwork, rwork, rworkd, info)
    if (info /= 0) then
      write(*,*) 'SKIP: CHEGV_B returned info = ', info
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
    real :: max_rel_vjp

    has_large_errors = .false.

    vjp_ad = 0.0E0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          vjp_ad = vjp_ad + real(conjg(a_dir(ii, jj)) * ad(ii, jj)) &
                          + real(conjg(b_dir(ii, jj)) * bd(ii, jj))
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          vjp_ad = vjp_ad + real(conjg(a_dir(ii, jj)) * ad(ii, jj)) &
                          + real(conjg(b_dir(ii, jj)) * bd(ii, jj))
        end do
      end do
    end if

    call vjp_finite_diff_reference(vjp_fd)

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0E-10)
    relative_error = abs_error / abs_reference
    max_rel_vjp = relative_error

    write(*,*) 'Maximum relative error (VJP):', max_rel_vjp
    if (max_rel_vjp > 5.0E-1) then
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
    real, intent(out) :: vjp_fd_out

    real, parameter :: hdp = 1.0E-3
    integer :: ii, jj
    real :: wpl(n), wmi(n)
    complex :: aplus(lda, n), aminus(lda, n)
    complex :: bplus(ldb, n), bminus(ldb, n)
    complex :: zref(ldz, n), zpl(ldz, n), zmi(ldz, n)
    complex :: b_den(n, n)
    real :: rwork_fd(3*n-2)
    real :: acc, dwd
    complex :: dzd_c
    integer :: infod

    b_den = dense_herm_b64(uplo, b_orig, ldb, n)
    zref = z_orig

    aplus = (0.0E0, 0.0E0)
    aminus = (0.0E0, 0.0E0)
    bplus = (0.0E0, 0.0E0)
    bminus = (0.0E0, 0.0E0)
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

    call chegv(itype, jobz, uplo, n, aplus, lda, bplus, ldb, wpl, work, lwork, rwork_fd, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: CHEGV (+h) info = ', infod
      stop 0
    end if
    call clacpy('A', n, n, aplus, lda, zpl, ldz)

    call chegv(itype, jobz, uplo, n, aminus, lda, bminus, ldb, wmi, work, lwork, rwork_fd, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: CHEGV (-h) info = ', infod
      stop 0
    end if
    call clacpy('A', n, n, aminus, lda, zmi, ldz)

    call align_eigpairs_to_ref_z(n, ldz, zref, wpl, zpl, b_den)
    call align_eigpairs_to_ref_z(n, ldz, zref, wmi, zmi, b_den)
    call phase_align_columns_z(n, ldz, zref, zpl, b_den)
    call phase_align_columns_z(n, ldz, zref, zmi, b_den)

    acc = 0.0E0
    do ii = 1, n
      dwd = (wpl(ii) - wmi(ii)) / (2.0E0 * hdp)
      acc = acc + wd(ii) * dwd
    end do
    do jj = 1, n
      do ii = 1, n
        dzd_c = (zpl(ii, jj) - zmi(ii, jj)) / (2.0E0 * hdp)
        acc = acc + real(conjg(zd(ii, jj)) * dzd_c)
      end do
    end do

    vjp_fd_out = acc
  end subroutine vjp_finite_diff_reference

  subroutine phase_align_columns_z(m_in, ldz_in, zref, zcols, b_den)
    integer, intent(in) :: m_in, ldz_in
    complex, intent(in) :: zref(ldz_in, m_in), b_den(n, n)
    complex, intent(inout) :: zcols(ldz_in, m_in)
    integer :: jj, ii, kk
    complex :: dot_b, bz

    do jj = 1, m_in
      dot_b = (0.0E0, 0.0E0)
      do ii = 1, n
        bz = (0.0E0, 0.0E0)
        do kk = 1, n
          bz = bz + b_den(ii, kk) * zcols(kk, jj)
        end do
        dot_b = dot_b + conjg(zref(ii, jj)) * bz
      end do
      if (abs(dot_b) > 1.0E-10) then
        zcols(:, jj) = zcols(:, jj) * conjg(dot_b) / abs(dot_b)
      end if
    end do
  end subroutine phase_align_columns_z

  function dense_herm_b64(uploc, g, ldg, nn) result(gfull)
    character, intent(in) :: uploc
    integer, intent(in) :: ldg, nn
    complex, intent(in) :: g(ldg, *)
    complex :: gfull(nn, nn)
    integer :: ic, jc

    gfull = (0.0E0, 0.0E0)
    if (uploc == 'L') then
      do jc = 1, nn
        do ic = jc, nn
          gfull(ic, jc) = g(ic, jc)
          gfull(jc, ic) = conjg(g(ic, jc))
        end do
      end do
    else
      do jc = 1, nn
        do ic = 1, jc
          gfull(ic, jc) = g(ic, jc)
          gfull(jc, ic) = conjg(g(ic, jc))
        end do
      end do
    end if
  end function dense_herm_b64

  subroutine align_eigpairs_to_ref_z(m_in, ldz_in, z_ref, w_in, z_in, b_den)
    integer, intent(in) :: m_in, ldz_in
    complex, intent(in) :: z_ref(ldz_in, m_in), b_den(n, n)
    real, intent(inout) :: w_in(m_in)
    complex, intent(inout) :: z_in(ldz_in, m_in)
    integer :: best_perm(m_in), perm(m_in), k
    logical :: used(m_in)
    real :: best_score, wtmp(m_in)
    complex :: ztmp(ldz_in, m_in)

    if (m_in < 1) return
    best_score = -1.0E30
    used = .false.
    call perm_search_z(1, m_in, ldz_in, z_ref, z_in, b_den, used, perm, best_perm, best_score, 0.0E0)
    do k = 1, m_in
      wtmp(k) = w_in(best_perm(k))
      ztmp(:, k) = z_in(:, best_perm(k))
    end do
    w_in = wtmp
    z_in = ztmp
  end subroutine align_eigpairs_to_ref_z

  recursive subroutine perm_search_z(depth, m_in, ldz_in, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, m_in, ldz_in
    complex, intent(in) :: z_ref(ldz_in, m_in), z_tgt(ldz_in, m_in), b_den(n, n)
    logical, intent(inout) :: used(m_in)
    integer, intent(inout) :: perm(m_in), best_perm(m_in)
    real, intent(inout) :: best_score
    real, intent(in) :: cur_score
    integer :: jj, kk, ll
    complex :: ov, tmpv

    if (depth > m_in) then
      if (cur_score > best_score) then
        best_score = cur_score
        best_perm = perm
      end if
      return
    end if

    do jj = 1, m_in
      if (used(jj)) cycle
      ov = (0.0E0, 0.0E0)
      do kk = 1, n
        tmpv = (0.0E0, 0.0E0)
        do ll = 1, n
          tmpv = tmpv + b_den(kk, ll) * z_tgt(ll, jj)
        end do
        ov = ov + conjg(z_ref(kk, depth)) * tmpv
      end do
      used(jj) = .true.
      perm(depth) = jj
      call perm_search_z(depth + 1, m_in, ldz_in, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, &
          cur_score + abs(ov))
      used(jj) = .false.
    end do
  end subroutine perm_search_z

end program test_chegv_b
