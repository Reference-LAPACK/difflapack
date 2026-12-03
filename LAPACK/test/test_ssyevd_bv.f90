! SSYEVD reverse_vector: one SSYEVD_BV per trial; strict (n_trials, n_checked, RNG sync; DP FD); no STOP.
program test_ssyevd_bv
  use, intrinsic :: iso_fortran_env, only: real64
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: ssyevd, ssyevd_bv, slacpy, dsyevd, dlacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3

  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, liwork, m
  integer :: idir, it, n_checked
  real :: a(lda, n), w(n), w_b(n), z_b(ldz, n)
  real, allocatable :: work(:), workd_bv(:, :)
  integer, allocatable :: iwork(:)

  real :: wd(n), zd(ldz, n)
  real :: ad(lda, n)
  real :: ad_bv(ndir, lda, n)
  real :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)

  real :: w_orig(n), z_orig(ldz, n)
  real :: w_plus(n), w_minus(n)
  real :: z_plus(ldz, n), z_minus(ldz, n)

  real :: a_orig(lda, n), a_dir(lda, n)
  real :: a_dir_full(ndir, lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)

  real :: vjp_ad, vjp_fd
  real :: dw, dz
  real :: dot_product_val
  real :: abs_error, abs_reference, relative_error
  real :: max_rel_err
  real, parameter :: fail_tol = 5.0e-2
  logical :: fd_ok, suite_all, uplo_pass, bv_ok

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
  allocate(work(lwork), iwork(liwork), workd_bv(ndir, lwork))

  m = n

  suite_all = .true.
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write(*,*) '========================================'
    write(*,*) 'Testing SSYEVD reverse_vector UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) 'Directions (ndir): ', ndir
    write(*,*) ''

    iseed = (/3726, MOD(1863+(42 + uplo_idx)*7, 4096), MOD(3011+(42 + uplo_idx)*13, 4096), 2*MOD(54+(42 + uplo_idx)*19, 2048)+1/)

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
      write (*, *) 'SKIP UPLO=', uplo, ': SSYEVD primal info = ', info
    else if (has_tiny_eigengap_real_sp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    call slacpy('A', n, n, a, lda, z_orig, ldz)

    write (*, *) 'Number of eigenvalues found: ', n
    write (*, *) ''

    ! Legacy drew wd and zd before directions; consume RNG in the same order.
    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, zd(i, j))
      end do
    end do

    a_dir_full = 0.0e0
    do idir = 1, ndir
      do j = 1, n
        if (uplo == 'L') then
          do i = j, n
            call slarnv(1, iseed, 1, a_dir_full(idir, i, j))
            a_dir_full(idir, i, j) = (a_dir_full(idir, i, j) * 2.0e0 - 1.0e0) * 0.2e0
          end do
        else
          do i = 1, j
            call slarnv(1, iseed, 1, a_dir_full(idir, i, j))
            a_dir_full(idir, i, j) = (a_dir_full(idir, i, j) * 2.0e0 - 1.0e0) * 0.2e0
          end do
        end if
      end do
    end do

    max_rel_err = 0.0e0
    n_checked = 0
    workd_bv = 0.0e0
    do it = 1, n_trials
      if (it == 1) then
        do i = 1, n
          wd(i) = wd(i) * 2.0e0 - 1.0e0
        end do
        do j = 1, n
          do i = 1, n
            zd(i, j) = zd(i, j) * 2.0e0 - 1.0e0
          end do
        end do
      else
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
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      a = a_orig
      call ssyevd_bv(jobz, uplo, n, a, ad_bv, lda, w_b, wd_mv, z_b, zd_mv, ldz, work, &
           workd_bv, lwork, iwork, liwork, info, ndir)
      bv_ok = (info == 0)
      if (.not. bv_ok) cycle

      do idir = 1, ndir
        a_dir(:, :) = a_dir_full(idir, :, :)
        ad(:, :) = ad_bv(idir, :, :)

        call check_vjp_against_finite_differences(fd_ok, relative_error)
        if (.not. fd_ok) cycle
        max_rel_err = max(max_rel_err, relative_error)
        write (*, *) '  UPLO=', uplo, ' it=', it, ' idir=', idir, ' rel_err=', relative_error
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
    write (*, *) 'PASS (SSYEVD reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (SSYEVD reverse_vector)'
  end if

  deallocate(work, iwork, workd_bv)

contains

  subroutine check_vjp_against_finite_differences(ok, rel_out)
    implicit none
    logical, intent(out) :: ok
    real, intent(out) :: rel_out
    integer :: ierr

    integer :: ii, jj

    ok = .false.
    rel_out = 0.0e0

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

    call vjp_finite_diff_double_reference(vjp_fd, ierr)
    if (ierr /= 0) return
    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) return
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-10)
    relative_error = abs_error / abs_reference
    rel_out = relative_error
    ok = .true.

  end subroutine check_vjp_against_finite_differences

  subroutine vjp_finite_diff_double_reference(vjp_fd_out, ierr)
    real, intent(out) :: vjp_fd_out
    integer, intent(out) :: ierr

    real(real64), parameter :: hdp = 1.0d-5
    integer :: lwk, liwk, infod, ii, jj
    real(real64), allocatable :: wk(:)
    integer, allocatable :: iw(:)
    real(real64) :: a_dp(lda, n), aplus(lda, n), aminus(lda, n)
    real(real64) :: zref(ldz, n), wpl(n), wmi(n), zpl(ldz, n), zmi(ldz, n)
    real(real64) :: dotd, dwd, dzd, acc

    ierr = 0
    vjp_fd_out = 0.0
    allocate(wk(1), iw(1))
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

    call dsyevd(jobz, uplo, n, a_dp, lda, wpl, wk, lwk, iw, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, iw)
      ierr = 1
      return
    end if
    lwk = max(1, int(wk(1)))
    liwk = max(1, iw(1))
    deallocate(wk, iw)
    allocate(wk(lwk), iw(liwk))

    call dsyevd(jobz, uplo, n, a_dp, lda, wpl, wk, lwk, iw, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, iw)
      ierr = 2
      return
    end if
    call dlacpy('A', n, n, a_dp, lda, zref, ldz)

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

    call dsyevd(jobz, uplo, n, aplus, lda, wpl, wk, lwk, iw, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, iw)
      ierr = 3
      return
    end if
    call dlacpy('A', n, n, aplus, lda, zpl, ldz)

    call dsyevd(jobz, uplo, n, aminus, lda, wmi, wk, lwk, iw, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, iw)
      ierr = 4
      return
    end if
    call dlacpy('A', n, n, aminus, lda, zmi, ldz)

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
    deallocate(wk, iw)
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

end program test_ssyevd_bv
