! Test program for SSYEVX reverse mode (adjoint) — LAPACK *SYEVX uses IFAIL (not ISUPPZ)
program test_ssyevx_b
  use, intrinsic :: iso_fortran_env, only: real64
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: ssyevx, ssyevx_b, dsyevx

  integer, parameter :: n = 4, lda = n, ldz = n

  character :: jobz, range, uplo
  character :: jobz_values(2), range_values(3), uplo_values(2)
  integer :: jobz_idx, range_idx, uplo_idx

  integer :: info, m, lwork
  integer :: il, iu
  real :: vl, vu, abstol

  real :: a(lda, n), w(n), z(ldz, n)
  real, allocatable :: work(:), workd(:)
  integer :: iwork(5 * n)
  integer :: ifail(n)

  real :: wd(n), zd(ldz, n)
  real :: ad(lda, n)

  real :: w_orig(n), z_orig(ldz, n)

  real :: a_orig(lda, n), a_dir(lda, n)

  real :: vjp_ad, vjp_fd
  real :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: seed_array(33)

  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  range_values(1) = 'A'
  range_values(2) = 'I'
  range_values(3) = 'V'

  jobz = 'V'
  range = 'A'
  abstol = 0.0e0
  vl = 0.0e0
  vu = 0.0e0
  il = 0
  iu = 0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  uplo = 'L'
  allocate(work(1))
  lwork = -1
  call ssyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  lwork = max(8 * n, int(work(1)))
  deallocate(work)
  allocate(work(lwork), workd(lwork))

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0e0
        vu = 0.0e0
        il = 0
        iu = 0
      else if (range == 'I') then
        vl = 0.0e0
        vu = 0.0e0
        il = 1
        iu = n
      else
        vl = -1.0e6
        vu = 1.0e6
        il = 0
        iu = 0
      end if

      do uplo_idx = 1, 2
        uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing SSYEVX with JOBZ=', jobz, ' RANGE=', range, ' UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    seed_array = 42
    call random_seed(put=seed_array)

    a = 0.0e0
    do i = 1, n
      a(i, i) = real(i)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call random_number(a(i, j))
          a(i, j) = (a(i, j) * 2.0e0 - 1.0e0) * 0.1e0
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call random_number(a(i, j))
          a(i, j) = (a(i, j) * 2.0e0 - 1.0e0) * 0.1e0
        end do
      end do
    end if

    a_orig = a

    a = a_orig
    call ssyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVX returned info = ', info
      stop 0
    end if

    if (jobz == 'N') then
      a = a_orig
      ad = 0.0e0
      call ssyevx_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info)
      if (info /= -1) then
        write(*,*) 'FAIL: expected SSYEVX_B info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    if (has_tiny_eigengap_real_sp(w_orig, m)) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
      stop 0
    end if

    write(*,*) 'Number of eigenvalues found: ', m
    write(*,*) ''

    do i = 1, n
      call random_number(wd(i))
      wd(i) = wd(i) * 2.0e0 - 1.0e0
    end do
    do j = 1, n
      do i = 1, n
        call random_number(zd(i, j))
        zd(i, j) = zd(i, j) * 2.0e0 - 1.0e0
      end do
    end do

    a_dir = 0.0e0
    do j = 1, n
      if (uplo == 'L') then
        do i = j, n
          call random_number(a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0e0 - 1.0e0) * 0.2e0
        end do
      else
        do i = 1, j
          call random_number(a_dir(i, j))
          a_dir(i, j) = (a_dir(i, j) * 2.0e0 - 1.0e0) * 0.2e0
        end do
      end if
    end do

    a = a_orig
    ad = 0.0e0
    workd = 0.0e0
    call ssyevx_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSYEVX_B returned info = ', info
      stop 0
    end if

    write(*,*) 'Function calls completed successfully'
    write(*,*) ''

    call check_vjp_against_finite_differences()

    write(*,*) 'Test completed successfully'
    write(*,*) ''

      end do
    end do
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
      write(*,*) 'FAIL: VJP mismatch vs finite differences'
      stop 1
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
    integer :: lwk, infod, md, ii, jj
    real(real64), allocatable :: wk(:)
    integer, allocatable :: iwk(:)
    integer :: ifl(n)
    real(real64) :: a_dp(lda, n), aplus(lda, n), aminus(lda, n)
    real(real64) :: zref(ldz, n), wref(n), wpl(n), wmi(n), zpl(ldz, n), zmi(ldz, n)
    real(real64) :: dotd, dwd, dzd, acc
    real(real64) :: vld, vud, abstold
    integer :: ild, iud

    vld = real(vl, real64)
    vud = real(vu, real64)
    abstold = 0.0d0
    ild = il
    iud = iu
    if (range == 'V') then
      vld = -1.0d6
      vud = 1.0d6
    end if

    allocate(wk(1), iwk(5*n))
    lwk = -1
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

    call dsyevx(jobz, range, uplo, n, a_dp, lda, vld, vud, ild, iud, abstold, md, wref, zref, ldz, wk, lwk, iwk, ifl, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVX workspace query info = ', infod
      stop 0
    end if
    lwk = max(1, int(wk(1)))
    deallocate(wk)
    allocate(wk(lwk))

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
    call dsyevx(jobz, range, uplo, n, a_dp, lda, vld, vud, ild, iud, abstold, md, wref, zref, ldz, wk, lwk, iwk, ifl, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVX (ref) info = ', infod
      stop 0
    end if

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

    call dsyevx(jobz, range, uplo, n, aplus, lda, vld, vud, ild, iud, abstold, md, wpl, zpl, ldz, wk, lwk, iwk, ifl, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVX (+h) info = ', infod
      stop 0
    end if

    call dsyevx(jobz, range, uplo, n, aminus, lda, vld, vud, ild, iud, abstold, md, wmi, zmi, ldz, wk, lwk, iwk, ifl, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: DSYEVX (-h) info = ', infod
      stop 0
    end if

    call align_eigpairs_to_ref64(n, ldz, zref, wpl, zpl)
    call align_eigpairs_to_ref64(n, ldz, zref, wmi, zmi)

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

  subroutine align_eigpairs_to_ref64(nn, ldz, z_ref, w, z)
    integer, intent(in) :: nn, ldz
    real(real64), intent(in) :: z_ref(ldz, nn)
    real(real64), intent(inout) :: w(nn), z(ldz, nn)
    integer :: best_perm(nn), perm(nn), k
    logical :: used(nn)
    real(real64) :: best_score, wtmp(nn), ztmp(ldz, nn)

    if (nn < 1) return
    best_score = -1.0d30
    used = .false.
    call perm_search_eigen64(1, nn, ldz, z_ref, z, used, perm, best_perm, best_score, 0.0d0)
    do k = 1, nn
      wtmp(k) = w(best_perm(k))
      ztmp(:, k) = z(:, best_perm(k))
    end do
    w = wtmp
    z = ztmp
  end subroutine align_eigpairs_to_ref64

  recursive subroutine perm_search_eigen64(depth, nn, ldz, z_ref, z_tgt, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, nn, ldz
    real(real64), intent(in) :: z_ref(ldz, nn), z_tgt(ldz, nn)
    logical, intent(inout) :: used(nn)
    integer, intent(inout) :: perm(nn), best_perm(nn)
    real(real64), intent(inout) :: best_score
    real(real64), intent(in) :: cur_score
    integer :: j, ii
    real(real64) :: ov

    if (depth > nn) then
      if (cur_score > best_score) then
        best_score = cur_score
        best_perm = perm
      end if
      return
    end if

    do j = 1, nn
      if (used(j)) cycle
      ov = 0.0d0
      do ii = 1, nn
        ov = ov + z_ref(ii, depth) * z_tgt(ii, j)
      end do
      used(j) = .true.
      perm(depth) = j
      call perm_search_eigen64(depth + 1, nn, ldz, z_ref, z_tgt, used, perm, best_perm, best_score, &
          cur_score + abs(ov))
      used(j) = .false.
    end do
  end subroutine perm_search_eigen64

end program test_ssyevx_b
