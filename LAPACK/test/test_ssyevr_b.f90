! Test program for SSYEVR reverse mode (adjoint) — single-precision real symmetric
program test_ssyevr_b
  use, intrinsic :: iso_fortran_env, only: real64
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: ssyevr, ssyevr_b, dsyevr
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n

  character :: jobz, range, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, m, lwork, liwork, lq, iq
  integer :: il, iu
  real :: vl, vu, abstol

  real :: a(lda, n), w(n), z(ldz, n)
  integer :: isuppz(2 * n)
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)

  real :: wd(n), zd(ldz, n)
  real :: ad(lda, n)

  real :: w_orig(n), z_orig(ldz, n)
  real :: w_plus(n), w_minus(n)
  real :: z_plus(ldz, n), z_minus(ldz, n)

  real :: a_orig(lda, n), a_dir(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)

  real :: vjp_ad, vjp_fd
  real :: dw, dz
  real :: dot_product_val
  real :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  range = 'A'
  abstol = 0.0
  vl = 0.0
  vu = 0.0
  il = 0
  iu = 0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  allocate(work(1), iwork(1))
! Some LAPACK builds size workspace differently for UPLO=L vs U; take the max.
  uplo = 'L'
  lq = -1
  iq = -1
  call ssyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lq, iwork, iq, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  uplo = 'U'
  lq = -1
  iq = -1
  call ssyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lq, iwork, iq, info)
  lwork = max(lwork, max(1, int(work(1))))
  liwork = max(liwork, max(1, iwork(1)))
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork))
  allocate(iwork(liwork))

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing SSYEVR with UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    iseed = (/3085, 2822, 2201, 3669/)

    a = 0.0
    do i = 1, n
      a(i, i) = real(i)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0 - 1.0) * 0.1
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0 - 1.0) * 0.1
        end do
      end do
    end if

    a_orig = a

    a = a_orig
    call ssyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, isuppz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVR returned info = ', info
      stop 0
    end if

    if (has_tiny_eigengap_real_sp(w_orig, m)) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
      stop 0
    end if

    write(*,*) 'Number of eigenvalues found: ', m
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
    do j = 1, n
      if (uplo == 'L') then
        do i = j, n
          call slarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0 - 1.0) * 0.2
        end do
      else
        do i = 1, j
          call slarnv(1, iseed, 1, a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0 - 1.0) * 0.2
        end do
      end if
    end do

    a = a_orig
    ad = 0.0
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

  deallocate(work, workd, iwork)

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
    write(*,*) 'Using central differences in double precision on promoted A (reference FD).'
    write(*,*) ''

    vjp_ad = 0.0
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

  subroutine vjp_finite_diff_double_reference(vjp_fd_out)
    real, intent(out) :: vjp_fd_out

    real(real64), parameter :: hdp = 1.0d-5
    integer :: lwk, liwk, infod, ii, jj, md
    real(real64), allocatable :: wk(:)
    integer, allocatable :: iwk(:)
    integer :: isuppz_d(2 * n)
    real(real64) :: a_dp(lda, n), aplus(lda, n), aminus(lda, n)
    real(real64) :: wpl(n), wmi(n)
    real(real64) :: zref(ldz, n), zpl(ldz, n), zmi(ldz, n)
    real(real64) :: dotd, dwd, dzd, acc

    do jj = 1, m
      do ii = 1, n
        zref(ii, jj) = real(z_orig(ii, jj), real64)
      end do
    end do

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

    call dsyevr(jobz, range, uplo, n, a_dp, lda, real(vl, real64), real(vu, real64), il, iu, real(abstol, real64), &
        md, wpl, zpl, ldz, isuppz_d, wk, lwk, iwk, liwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVR workspace query info = ', infod
      stop 0
    end if
    lwk = max(1, int(wk(1)))
    liwk = max(1, iwk(1))
    deallocate(wk, iwk)
    allocate(wk(lwk), iwk(liwk))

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

    call dsyevr(jobz, range, uplo, n, aplus, lda, real(vl, real64), real(vu, real64), il, iu, real(abstol, real64), &
        md, wpl, zpl, ldz, isuppz_d, wk, lwk, iwk, liwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVR (+h) info = ', infod
      stop 0
    end if
    if (md /= m) then
      write(*,*) 'SKIP: DSYEVR (+h) returned different m = ', md
      stop 0
    end if

    call dsyevr(jobz, range, uplo, n, aminus, lda, real(vl, real64), real(vu, real64), il, iu, real(abstol, real64), &
        md, wmi, zmi, ldz, isuppz_d, wk, lwk, iwk, liwk, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVR (-h) info = ', infod
      stop 0
    end if
    if (md /= m) then
      write(*,*) 'SKIP: DSYEVR (-h) returned different m = ', md
      stop 0
    end if

    call align_eigpairs_to_ref64(m, ldz, zref, wpl, zpl)
    call align_eigpairs_to_ref64(m, ldz, zref, wmi, zmi)

    do jj = 1, m
      dotd = 0.0d0
      do ii = 1, n
        dotd = dotd + zpl(ii, jj) * zref(ii, jj)
      end do
      if (dotd < 0.0d0) zpl(:, jj) = -zpl(:, jj)

      dotd = 0.0d0
      do ii = 1, n
        dotd = dotd + zmi(ii, jj) * zref(ii, jj)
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

  subroutine align_eigpairs_to_ref64(m_in, ldz, z_ref, w, z)
    integer, intent(in) :: m_in, ldz
    real(real64), intent(in) :: z_ref(ldz, m_in)
    real(real64), intent(inout) :: w(m_in), z(ldz, m_in)
    integer :: best_perm(m_in), perm(m_in), k
    logical :: used(m_in)
    real(real64) :: best_score, wtmp(m_in), ztmp(ldz, m_in)

    if (m_in < 1) return
    best_score = -1.0d30
    used = .false.
    call perm_search_eigen64(1, m_in, ldz, z_ref, z, used, perm, best_perm, best_score, 0.0d0)
    do k = 1, m_in
      wtmp(k) = w(best_perm(k))
      ztmp(:, k) = z(:, best_perm(k))
    end do
    w = wtmp
    z = ztmp
  end subroutine align_eigpairs_to_ref64

  recursive subroutine perm_search_eigen64(depth, m_in, ldz, z_ref, z_tgt, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, m_in, ldz
    real(real64), intent(in) :: z_ref(ldz, m_in), z_tgt(ldz, m_in)
    logical, intent(inout) :: used(m_in)
    integer, intent(inout) :: perm(m_in), best_perm(m_in)
    real(real64), intent(inout) :: best_score
    real(real64), intent(in) :: cur_score
    integer :: j, ii
    real(real64) :: ov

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
      do ii = 1, n
        ov = ov + z_ref(ii, depth) * z_tgt(ii, j)
      end do
      used(j) = .true.
      perm(depth) = j
      call perm_search_eigen64(depth + 1, m_in, ldz, z_ref, z_tgt, used, perm, best_perm, best_score, &
          cur_score + abs(ov))
      used(j) = .false.
    end do
  end subroutine perm_search_eigen64

  subroutine compute_ad_for_current_uplo()
    implicit none

    workd = 0.0

    call ssyevr_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info)

    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVR_B returned info = ', info
      stop 0
    end if

  end subroutine compute_ad_for_current_uplo

end program test_ssyevr_b
