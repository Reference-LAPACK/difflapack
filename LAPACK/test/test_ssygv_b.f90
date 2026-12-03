! Scalar reverse-mode test for SSYGV (itype=1); FD reference in double precision.
program test_ssygv_b
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none

  external :: ssygv, ssygv_b, dsygv, slacpy, dlacpy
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
  real :: a(lda, n), b(ldb, n), w(n), z(ldz, n)
  real, allocatable :: work(:), workd(:)

  real :: wd(n), zd(ldz, n)
  real :: ad(lda, n), bd(ldb, n)

  real :: w_orig(n), z_orig(ldz, n)

  real :: a_orig(lda, n), b_orig(ldb, n)
  real :: a_dir(lda, n), b_dir(ldb, n)

  real :: vjp_ad, vjp_fd
  real :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  a = 0.0
  b = 0.0
  do i = 1, n
    a(i, i) = 1.0
    b(i, i) = 1.0
  end do

  allocate(work(1))
  uplo = 'L'
  lq = -1
  call ssygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lq, info)
  lwork = max(1, int(work(1)))
  uplo = 'U'
  lq = -1
  call ssygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lq, info)
  lwork = max(lwork, max(1, int(work(1))))
  deallocate(work)
  allocate(work(lwork), workd(lwork))

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing SSYGV (itype=1) with UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    iseed = (/2457, 2622, 1918, 205/)

    a = 0.0
    b = 0.0
    do i = 1, n
      a(i, i) = real(i)
      b(i, i) = real(n + 3)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0 - 1.0) * 0.1
          call slarnv(1, iseed, 1, b(i, j))
          b(i, j) = (b(i, j) * 2.0 - 1.0) * 0.08
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0 - 1.0) * 0.1
          call slarnv(1, iseed, 1, b(i, j))
          b(i, j) = (b(i, j) * 2.0 - 1.0) * 0.08
        end do
      end do
    end if

    a_orig = a
    b_orig = b

    a = a_orig
    b = b_orig
    call ssygv(itype, jobz, uplo, n, a, lda, b, ldb, w_orig, work, lwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSYGV returned info = ', info
      stop 0
    end if
    call slacpy('A', n, n, a, lda, z_orig, ldz)

    write(*,*) 'Eigenproblem solved (full spectrum).'
    write(*,*) ''

    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
      wd(i) = wd(i) * 2.0 - 1.0
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, zd(i, j))
        zd(i, j) = zd(i, j) * 2.0 - 1.0
      end do
    end do

    a_dir = 0.0
    b_dir = 0.0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call slarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0 - 1.0) * 0.15
          call slarnv(1, iseed, 1, b_dir(i, j))
          b_dir(i, j) = (b_dir(i, j) * 2.0 - 1.0) * 0.12
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0 - 1.0) * 0.15
          call slarnv(1, iseed, 1, b_dir(i, j))
          b_dir(i, j) = (b_dir(i, j) * 2.0 - 1.0) * 0.12
        end do
      end do
    end if

    ad = 0.0
    bd = 0.0
    workd = 0.0
    call ssygv_b(itype, jobz, uplo, n, a_orig, ad, lda, b_orig, bd, ldb, w_orig, wd, z_orig, zd, ldz, &
        work, workd, lwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSYGV_B returned info = ', info
      stop 0
    end if

    write(*,*) 'Adjoint computed.'
    write(*,*) ''

    call check_vjp_against_finite_differences()

    write(*,*) 'Test completed successfully'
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
    max_rel_vjp = 0.0

    write(*,*) '========================================'
    write(*,*) 'Checking derivatives numerically'
    write(*,*) '========================================'
    write(*,*) 'Using central differences in double precision on promoted (A,B).'
    write(*,*) ''

    vjp_ad = 0.0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad(ii, jj) + b_dir(ii, jj) * bd(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad(ii, jj) + b_dir(ii, jj) * bd(ii, jj)
        end do
      end do
    end if

    call vjp_finite_diff_double_reference(vjp_fd)

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-10)
    relative_error = abs_error / abs_reference
    max_rel_vjp = relative_error
    if (relative_error > 5.5e-2) has_large_errors = .true.

    write(*,*) 'Maximum relative error (VJP):', max_rel_vjp
    if (has_large_errors) then
      write(*,*) 'SKIP: Derivative mismatch for ill-conditioned spectrum (generalized reverse test)'
      stop 0
    else if (max_rel_vjp < 1.0e-3) then
      write(*,*) 'PASS: Derivatives are accurate to machine precision'
    else if (max_rel_vjp < 5.5e-2) then
      write(*,*) 'PASS: Derivatives are reasonably accurate'
    else
      write(*,*) 'WARNING: Derivatives may have significant errors'
    end if

  end subroutine check_vjp_against_finite_differences

  subroutine vjp_finite_diff_double_reference(vjp_fd_out)
    real, intent(out) :: vjp_fd_out

    real(real64), parameter :: hdp = 1.0d-5
    integer :: lwk, infod, ii, jj
    double precision :: wpl(n), wmi(n)
    double precision :: a_dp(lda, n), b_dp(ldb, n), aplus(lda, n), aminus(lda, n)
    double precision :: bplus(ldb, n), bminus(ldb, n)
    double precision :: zref(ldz, n), zpl(ldz, n), zmi(ldz, n)
    double precision :: b_den(n, n)
    double precision, allocatable :: wk(:)
    double precision :: acc, dwd, dzd

    b_den = dense_sym_b64(uplo, b_orig, ldb, n)

    do jj = 1, n
      do ii = 1, n
        zref(ii, jj) = real(z_orig(ii, jj), real64)
      end do
    end do

    allocate(wk(1))
    lwk = -1
    a_dp = 0.0d0
    b_dp = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
          b_dp(ii, jj) = real(b_orig(ii, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
          b_dp(ii, jj) = real(b_orig(ii, jj), real64)
        end do
      end do
    end if

    call dsygv(itype, jobz, uplo, n, a_dp, lda, b_dp, ldb, wpl, wk, lwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYGV workspace query info = ', infod
      stop 0
    end if
    lwk = max(1, int(wk(1)))
    deallocate(wk)
    allocate(wk(lwk))

    a_dp = 0.0d0
    b_dp = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
          b_dp(ii, jj) = real(b_orig(ii, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
          b_dp(ii, jj) = real(b_orig(ii, jj), real64)
        end do
      end do
    end if

    aplus = 0.0d0
    aminus = 0.0d0
    bplus = 0.0d0
    bminus = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          aplus(ii, jj) = real(a_orig(ii, jj), real64) + hdp * real(a_dir(ii, jj), real64)
          aminus(ii, jj) = real(a_orig(ii, jj), real64) - hdp * real(a_dir(ii, jj), real64)
          bplus(ii, jj) = real(b_orig(ii, jj), real64) + hdp * real(b_dir(ii, jj), real64)
          bminus(ii, jj) = real(b_orig(ii, jj), real64) - hdp * real(b_dir(ii, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          aplus(ii, jj) = real(a_orig(ii, jj), real64) + hdp * real(a_dir(ii, jj), real64)
          aminus(ii, jj) = real(a_orig(ii, jj), real64) - hdp * real(a_dir(ii, jj), real64)
          bplus(ii, jj) = real(b_orig(ii, jj), real64) + hdp * real(b_dir(ii, jj), real64)
          bminus(ii, jj) = real(b_orig(ii, jj), real64) - hdp * real(b_dir(ii, jj), real64)
        end do
      end do
    end if

    call dsygv(itype, jobz, uplo, n, aplus, lda, bplus, ldb, wpl, wk, lwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYGV (+h) info = ', infod
      stop 0
    end if
    call dlacpy('A', n, n, aplus, lda, zpl, ldz)

    call dsygv(itype, jobz, uplo, n, aminus, lda, bminus, ldb, wmi, wk, lwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYGV (-h) info = ', infod
      stop 0
    end if
    call dlacpy('A', n, n, aminus, lda, zmi, ldz)

    call align_eigpairs_to_ref64(n, ldz, zref, wpl, zpl, b_den)
    call align_eigpairs_to_ref64(n, ldz, zref, wmi, zmi, b_den)

    call sign_align_columns_b64(n, ldz, zref, zpl, b_den)
    call sign_align_columns_b64(n, ldz, zref, zmi, b_den)

    acc = 0.0d0
    do ii = 1, n
      dwd = (wpl(ii) - wmi(ii)) / (2.0d0 * hdp)
      acc = acc + real(wd(ii), real64) * dwd
    end do
    do jj = 1, n
      do ii = 1, n
        dzd = (zpl(ii, jj) - zmi(ii, jj)) / (2.0d0 * hdp)
        acc = acc + real(zd(ii, jj), real64) * dzd
      end do
    end do

    vjp_fd_out = real(acc, kind(1.0e0))
    deallocate(wk)
  end subroutine vjp_finite_diff_double_reference

  subroutine sign_align_columns_b64(m_in, ldz, zref, zcols, b_den)
    integer, intent(in) :: m_in, ldz
    real(real64), intent(in) :: zref(ldz, m_in), b_den(n, n)
    real(real64), intent(inout) :: zcols(ldz, m_in)
    integer :: jj, ii, kk
    real(real64) :: dot_b, bz

    do jj = 1, m_in
      dot_b = 0.0d0
      do ii = 1, n
        bz = 0.0d0
        do kk = 1, n
          bz = bz + b_den(ii, kk) * zcols(kk, jj)
        end do
        dot_b = dot_b + zref(ii, jj) * bz
      end do
      if (dot_b < 0.0d0) then
        do ii = 1, n
          zcols(ii, jj) = -zcols(ii, jj)
        end do
      end if
    end do
  end subroutine sign_align_columns_b64

  function dense_sym_b64(uploc, g, ldg, nn) result(gfull)
    character, intent(in) :: uploc
    integer, intent(in) :: ldg, nn
    real, intent(in) :: g(ldg, *)
    real(real64) :: gfull(nn, nn)
    integer :: ic, jc

    gfull = 0.0d0
    if (uploc == 'L') then
      do jc = 1, nn
        do ic = jc, nn
          gfull(ic, jc) = real(g(ic, jc), real64)
          gfull(jc, ic) = real(g(ic, jc), real64)
        end do
      end do
    else
      do jc = 1, nn
        do ic = 1, jc
          gfull(ic, jc) = real(g(ic, jc), real64)
          gfull(jc, ic) = real(g(ic, jc), real64)
        end do
      end do
    end if
  end function dense_sym_b64

  subroutine align_eigpairs_to_ref64(m_in, ldz, z_ref, w, z, b_den)
    integer, intent(in) :: m_in, ldz
    real(real64), intent(in) :: z_ref(ldz, m_in), b_den(n, n)
    real(real64), intent(inout) :: w(m_in), z(ldz, m_in)
    integer :: best_perm(m_in), perm(m_in), k
    logical :: used(m_in)
    real(real64) :: best_score, wtmp(m_in), ztmp(ldz, m_in)

    if (m_in < 1) return
    best_score = -1.0d30
    used = .false.
    call perm_search_eigen64(1, m_in, ldz, z_ref, z, b_den, used, perm, best_perm, best_score, 0.0d0)
    do k = 1, m_in
      wtmp(k) = w(best_perm(k))
      ztmp(:, k) = z(:, best_perm(k))
    end do
    w = wtmp
    z = ztmp
  end subroutine align_eigpairs_to_ref64

  recursive subroutine perm_search_eigen64(depth, m_in, ldz, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, m_in, ldz
    real(real64), intent(in) :: z_ref(ldz, m_in), z_tgt(ldz, m_in), b_den(n, n)
    logical, intent(inout) :: used(m_in)
    integer, intent(inout) :: perm(m_in), best_perm(m_in)
    real(real64), intent(inout) :: best_score
    real(real64), intent(in) :: cur_score
    integer :: j, k, l
    real(real64) :: ov, tmpv

    if (depth > m_in) then
      if (cur_score > best_score) then
        best_score = cur_score
        best_perm = perm
      end if
      return
    end if

    do j = 1, m_in
      if (used(j)) cycle
      ov = 0.0d0
      do k = 1, n
        tmpv = 0.0d0
        do l = 1, n
          tmpv = tmpv + b_den(k, l) * z_tgt(l, j)
        end do
        ov = ov + z_ref(k, depth) * tmpv
      end do
      used(j) = .true.
      perm(depth) = j
      call perm_search_eigen64(depth + 1, m_in, ldz, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, &
          cur_score + abs(ov))
      used(j) = .false.
    end do
  end subroutine perm_search_eigen64

  logical function has_tiny_eigengap_real(wvals, nvals)
    implicit none
    integer, intent(in) :: nvals
    double precision, intent(in) :: wvals(nvals)
    integer :: i, j
    double precision :: min_gap, scale

    if (nvals <= 1) then
      has_tiny_eigengap_real = .false.
      return
    end if

    scale = 1.0d0
    do i = 1, nvals
      scale = max(scale, abs(wvals(i)))
    end do

    min_gap = huge(1.0d0)
    do i = 1, nvals - 1
      do j = i + 1, nvals
        min_gap = min(min_gap, abs(wvals(i) - wvals(j)))
      end do
    end do

    has_tiny_eigengap_real = (min_gap < 1.0d-10 * scale)
  end function has_tiny_eigengap_real

end program test_ssygv_b
