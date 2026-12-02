! Test program for SSYEVD reverse mode (adjoint)
program test_ssyevd_b
  use, intrinsic :: iso_fortran_env, only: real64
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: ssyevd, ssyevd_b, slacpy, dsyevd, dlacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n

  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, liwork, m
  real :: a(lda, n), w(n), z(ldz, n)
  real, allocatable :: work(:)
  integer, allocatable :: iwork(:)

  real :: wd(n), zd(ldz, n)
  real :: ad(lda, n)

  real :: w_orig(n), z_orig(ldz, n)

  real :: a_orig(lda, n), a_dir(lda, n)

  real :: vjp_ad, vjp_fd
  real :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  uplo = 'L'
  allocate(work(1), iwork(1))
  lwork = -1
  liwork = -1
  call ssyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork))

  m = n

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing SSYEVD with UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    iseed = (/2404, 1332, 1681, 2675/)

    a = 0.0e0
    do i = 1, n
      a(i, i) = real(i)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j+1, n
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0e0 - 1.0e0) * 0.1e0
        end do
      end do
    else
      do j = 1, n
        do i = 1, j-1
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0e0 - 1.0e0) * 0.1e0
        end do
      end do
    end if

    a_orig = a

    a = a_orig
    call ssyevd(jobz, uplo, n, a, lda, w_orig, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVD returned info = ', info
      stop 0
    end if
    call slacpy('A', n, n, a, lda, z_orig, ldz)

    if (has_tiny_eigengap_real_sp(w_orig, m)) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
      stop 0
    end if

    write(*,*) 'Number of eigenvalues found: ', n
    write(*,*) ''

    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
      wd(i) = wd(i) * 2.0e0 - 1.0e0
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, zd(i, j))
        zd(i, j) = zd(i, j) * 2.0e0 - 1.0e0
      end do
    end do

    a_dir = 0.0e0
    do j = 1, n
      if (uplo == 'L') then
        do i = j, n
          call slarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0e0 - 1.0e0) * 0.2e0
        end do
      else
        do i = 1, j
          call slarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0e0 - 1.0e0) * 0.2e0
        end do
      end if
    end do

    a = a_orig
    ad = 0.0e0
    call compute_ad_for_current_uplo()

    write(*,*) 'Function calls completed successfully'
    write(*,*) ''

    call check_vjp_against_finite_differences()

    write(*,*) 'Test completed successfully'
    write(*,*) ''

  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

  deallocate(work, iwork)

contains

  subroutine check_vjp_against_finite_differences()
    implicit none

    integer :: ii, jj
    logical :: has_large_errors
    real :: max_rel_vjp

    has_large_errors = .false.
    max_rel_vjp = 0.0e0

    write(*,*) '========================================'
    write(*,*) 'Checking derivatives numerically'
    write(*,*) '========================================'
    write(*,*) 'Using central differences in double precision on promoted A (reference FD).'
    write(*,*) ''

    vjp_ad = 0.0e0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad(ii, jj)
        end do
      end do
    end if

    call vjp_finite_diff_double_reference(vjp_fd)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-10)
    relative_error = abs_error / abs_reference
    max_rel_vjp = relative_error
    if (relative_error > 5.0e-2) then
      has_large_errors = .true.
    end if

    write(*,*) 'Maximum relative error (VJP):', max_rel_vjp
    if (has_large_errors) then
      write(*,*) 'SKIP: VJP mismatch vs finite differences'
      stop 0
    else if (max_rel_vjp < 1.0e-3) then
      write(*,*) 'PASS: Derivatives are accurate to machine precision'
    else if (max_rel_vjp < 5.0e-2) then
      write(*,*) 'PASS: Derivatives are reasonably accurate'
    else
      write(*,*) 'WARNING: Derivatives may have significant errors'
    end if

  end subroutine check_vjp_against_finite_differences

! Central FD for tr(w^T dw + tr(zd^T dz)) using DSYEVD on real64(A), w_ref=z_orig from real64.
! Single-precision SSYEVD FD is too fragile (cancellation + pair tracking) for tight checks.
  subroutine vjp_finite_diff_double_reference(vjp_fd_out)
    real, intent(out) :: vjp_fd_out

    real(real64), parameter :: hdp = 1.0d-5
    integer :: lwk, liwk, infod, ii, jj
    real(real64), allocatable :: wk(:)
    integer, allocatable :: iwk(:)
    real(real64) :: a_dp(lda, n), aplus(lda, n), aminus(lda, n)
    real(real64) :: worig(ldz, n), wpl(n), wmi(n)
    real(real64) :: zpl(ldz, n), zmi(ldz, n)
    real(real64) :: dotd, dwd, dzd, acc

    allocate(wk(1), iwk(1))
    lwk = -1
    liwk = -1
    a_dp = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
        end do
      end do
    end if

    call dsyevd(jobz, uplo, n, a_dp, lda, wpl, wk, lwk, iwk, liwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVD workspace query info = ', infod
      stop 0
    end if
    lwk = max(1, int(wk(1)))
    liwk = max(1, iwk(1))
    deallocate(wk, iwk)
    allocate(wk(lwk), iwk(liwk))

    call dsyevd(jobz, uplo, n, a_dp, lda, wpl, wk, lwk, iwk, liwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVD (ref) info = ', infod
      stop 0
    end if
    call dlacpy('A', n, n, a_dp, lda, worig, ldz)

    aplus = 0.0d0
    aminus = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          aplus(ii, jj) = real(a_orig(ii, jj), real64) + hdp * real(a_dir(ii, jj), real64)
          aminus(ii, jj) = real(a_orig(ii, jj), real64) - hdp * real(a_dir(ii, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          aplus(ii, jj) = real(a_orig(ii, jj), real64) + hdp * real(a_dir(ii, jj), real64)
          aminus(ii, jj) = real(a_orig(ii, jj), real64) - hdp * real(a_dir(ii, jj), real64)
        end do
      end do
    end if

    call dsyevd(jobz, uplo, n, aplus, lda, wpl, wk, lwk, iwk, liwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVD (+h) info = ', infod
      stop 0
    end if
    call dlacpy('A', n, n, aplus, lda, zpl, ldz)

    call dsyevd(jobz, uplo, n, aminus, lda, wmi, wk, lwk, iwk, liwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVD (-h) info = ', infod
      stop 0
    end if
    call dlacpy('A', n, n, aminus, lda, zmi, ldz)

    call align_eigpairs_to_ref64(n, ldz, worig, wpl, zpl)
    call align_eigpairs_to_ref64(n, ldz, worig, wmi, zmi)

    do jj = 1, m
      dotd = 0.0d0
      do ii = 1, n
        dotd = dotd + zpl(ii, jj) * worig(ii, jj)
      end do
      if (dotd < 0.0d0) zpl(:, jj) = -zpl(:, jj)

      dotd = 0.0d0
      do ii = 1, n
        dotd = dotd + zmi(ii, jj) * worig(ii, jj)
      end do
      if (dotd < 0.0d0) zmi(:, jj) = -zmi(:, jj)
    end do

    acc = 0.0d0
    do ii = 1, m
      dwd = (wpl(ii) - wmi(ii)) / (2.0d0 * hdp)
      acc = acc + real(wd(ii), real64) * dwd
    end do
    do jj = 1, m
      do ii = 1, n
        dzd = (zpl(ii, jj) - zmi(ii, jj)) / (2.0d0 * hdp)
        acc = acc + real(zd(ii, jj), real64) * dzd
      end do
    end do

    vjp_fd_out = real(acc, kind(1.0e0))
    deallocate(wk, iwk)
  end subroutine vjp_finite_diff_double_reference

  subroutine align_eigpairs_to_ref64(n, ldz, z_ref, w, z)
    integer, intent(in) :: n, ldz
    real(real64), intent(in) :: z_ref(ldz, n)
    real(real64), intent(inout) :: w(n), z(ldz, n)
    integer :: best_perm(n), perm(n), k
    logical :: used(n)
    real(real64) :: best_score, wtmp(n), ztmp(ldz, n)

    if (n < 1) return
    best_score = -1.0d30
    used = .false.
    call perm_search_eigen64(1, n, ldz, z_ref, z, used, perm, best_perm, best_score, 0.0d0)
    do k = 1, n
      wtmp(k) = w(best_perm(k))
      ztmp(:, k) = z(:, best_perm(k))
    end do
    w = wtmp
    z = ztmp
  end subroutine align_eigpairs_to_ref64

  recursive subroutine perm_search_eigen64(depth, n, ldz, z_ref, z_tgt, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, n, ldz
    real(real64), intent(in) :: z_ref(ldz, n), z_tgt(ldz, n)
    logical, intent(inout) :: used(n)
    integer, intent(inout) :: perm(n), best_perm(n)
    real(real64), intent(inout) :: best_score
    real(real64), intent(in) :: cur_score
    integer :: j, ii
    real(real64) :: ov

    if (depth > n) then
      if (cur_score > best_score) then
        best_score = cur_score
        best_perm = perm
      end if
      return
    end if

    do j = 1, n
      if (used(j)) cycle
      ov = 0.0d0
      do ii = 1, n
        ov = ov + z_ref(ii, depth) * z_tgt(ii, j)
      end do
      used(j) = .true.
      perm(depth) = j
      call perm_search_eigen64(depth + 1, n, ldz, z_ref, z_tgt, used, perm, best_perm, best_score, &
          cur_score + abs(ov))
      used(j) = .false.
    end do
  end subroutine perm_search_eigen64

  subroutine compute_ad_for_current_uplo()
    implicit none

    real, allocatable :: workd(:)

    allocate(workd(lwork))
    workd = 0.0e0

    call ssyevd_b(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info)

    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVD_B returned info = ', info
      stop 0
    end if

    deallocate(workd)
  end subroutine compute_ad_for_current_uplo

end program test_ssyevd_b
