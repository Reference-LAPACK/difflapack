! SSBEVD reverse_vector: strict (n_trials, w_b/z_b, n_checked, RNG sync; DP FD via DSBEVD); no STOP.
program test_ssbevd_bv
  use, intrinsic :: iso_fortran_env, only: real64
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: ssbevd, ssbevd_bv, dsbevd
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, idir, it, n_checked, m

  integer :: info, lwork, liwork
  real :: ab(ldab, n), w(n), w_b(n), z(ldz, n), z_b(ldz, n)
  real, allocatable :: work(:), workd(:, :)
  integer, allocatable :: iwork(:)

  real :: wd(n), zd(ldz, n)
  real :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)
  real :: abd(ndir, ldab, n)

  real :: ab_orig(ldab, n)
  real :: w_orig(n), z_orig(ldz, n)
  real :: ab_dir(ldab, n)
  real :: ab_dir_full(ndir, ldab, n)

  real :: vjp_ad, vjp_fd
  real :: abs_error, abs_reference, relative_error, max_rel_err
  real, parameter :: fail_tol = 5.0e-2
  logical :: fd_ok, suite_all, uplo_pass

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  m = n

  allocate(work(1), iwork(1))
  uplo = 'L'
  lwork = -1
  liwork = -1
  call ssbevd(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  uplo = 'U'
  lwork = -1
  liwork = -1
  call ssbevd(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(lwork, max(1, int(work(1))))
  liwork = max(liwork, max(1, iwork(1)))
  deallocate(work, iwork)
  allocate(work(lwork), workd(ndir, lwork), iwork(liwork))

  suite_all = .true.
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write (*, *) '========================================'
    write (*, *) 'Testing SSBEVD reverse_vector with UPLO=', uplo
    write (*, *) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/3384, MOD(2487+(42 + uplo_idx)*7, 4096), MOD(315+(42 + uplo_idx)*13, 4096), 2*MOD(1259+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = 0.0e0
    do j = 1, n
      do i = 1, ldab
        call slarnv(1, iseed, 1, ab_orig(i, j))
        ab_orig(i, j) = (ab_orig(i, j) * 2.0e0 - 1.0e0) * 0.1e0
      end do
      if (uplo == 'L') then
        ab_orig(1, j) = real(j)
      else
        ab_orig(kd + 1, j) = real(j)
      end if
    end do

    ab_dir_full = 0.0e0
    do idir = 1, ndir
      do j = 1, n
        do i = 1, ldab
          call slarnv(1, iseed, 1, ab_dir_full(idir, i, j))
          ab_dir_full(idir, i, j) = (ab_dir_full(idir, i, j) * 2.0e0 - 1.0e0) * 0.2e0
        end do
      end do
    end do

    ab = ab_orig
    call ssbevd(jobz, uplo, n, kd, ab, ldab, w_orig, z_orig, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': SSBEVD primal info = ', info
    else if (has_tiny_eigengap_real_sp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, zd(i, j))
      end do
    end do

    max_rel_err = 0.0e0
    n_checked = 0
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

      ab = ab_orig
      abd = 0.0e0
      work = 0.0e0
      workd = 0.0e0
      call ssbevd_bv(jobz, uplo, n, kd, ab, abd, ldab, w_b, wd_mv, z_b, zd_mv, ldz, work, workd, lwork, iwork, liwork, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        ab_dir(:, :) = ab_dir_full(idir, :, :)

        call check_vjp_against_finite_differences(idir, fd_ok, relative_error)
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
    write (*, *) 'PASS (SSBEVD reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (SSBEVD reverse_vector)'
  end if

  deallocate(work, workd, iwork)

contains

  subroutine check_vjp_against_finite_differences(idir_fd, ok, rel_out)
    integer, intent(in) :: idir_fd
    logical, intent(out) :: ok
    real, intent(out) :: rel_out
    integer :: ierr
    integer :: jj, ii

    ok = .false.
    rel_out = 0.0e0

    vjp_ad = 0.0e0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          vjp_ad = vjp_ad + ab_dir(1 + ii - jj, jj) * abd(idir_fd, 1 + ii - jj, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          vjp_ad = vjp_ad + ab_dir(kd + 1 + ii - jj, jj) * abd(idir_fd, kd + 1 + ii - jj, jj)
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
    real(real64) :: ab0(ldab, n), abp(ldab, n), abm(ldab, n), adir(ldab, n)
    real(real64) :: zref(ldz, n), wref(n), wpl(n), wmi(n), zpl(ldz, n), zmi(ldz, n)
    real(real64) :: dotd, dwd, dzd, acc

    ierr = 0
    vjp_fd_out = 0.0

    call promote_band_to_dp(uplo, ab_orig, ab0)
    call promote_band_to_dp(uplo, ab_dir, adir)

    allocate(wk(1), iw(1))
    lwk = -1
    liwk = -1
    call dsbevd(jobz, uplo, n, kd, ab0, ldab, wref, zref, ldz, wk, lwk, iw, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, iw)
      ierr = 1
      return
    end if
    lwk = max(1, int(wk(1)))
    liwk = max(1, iw(1))
    deallocate(wk, iw)
    allocate(wk(lwk), iw(liwk))

    call promote_band_to_dp(uplo, ab_orig, ab0)
    call dsbevd(jobz, uplo, n, kd, ab0, ldab, wref, zref, ldz, wk, lwk, iw, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, iw)
      ierr = 2
      return
    end if

    call band_perturb_dp(uplo, ab_orig, ab_dir, hdp, abp)
    call band_perturb_dp(uplo, ab_orig, ab_dir, -hdp, abm)

    call dsbevd(jobz, uplo, n, kd, abp, ldab, wpl, zpl, ldz, wk, lwk, iw, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, iw)
      ierr = 3
      return
    end if
    call dsbevd(jobz, uplo, n, kd, abm, ldab, wmi, zmi, ldz, wk, lwk, iw, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, iw)
      ierr = 4
      return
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
    deallocate(wk, iw)
  end subroutine vjp_finite_diff_double_reference

  subroutine promote_band_to_dp(upl, ab_sp, ab_dp)
    character, intent(in) :: upl
    real, intent(in) :: ab_sp(ldab, n)
    real(real64), intent(out) :: ab_dp(ldab, n)
    integer :: jj, ii

    ab_dp = 0.0d0
    if (upl == 'L') then
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          ab_dp(1 + ii - jj, jj) = real(ab_sp(1 + ii - jj, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          ab_dp(kd + 1 + ii - jj, jj) = real(ab_sp(kd + 1 + ii - jj, jj), real64)
        end do
      end do
    end if
  end subroutine promote_band_to_dp

  subroutine band_perturb_dp(upl, ab0_sp, dir_sp, hdel, ab_out)
    character, intent(in) :: upl
    real, intent(in) :: ab0_sp(ldab, n), dir_sp(ldab, n)
    real(real64), intent(in) :: hdel
    real(real64), intent(out) :: ab_out(ldab, n)
    integer :: jj, ii

    ab_out = 0.0d0
    if (upl == 'L') then
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          ab_out(1 + ii - jj, jj) = real(ab0_sp(1 + ii - jj, jj), real64) + hdel * real(dir_sp(1 + ii - jj, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          ab_out(kd + 1 + ii - jj, jj) = real(ab0_sp(kd + 1 + ii - jj, jj), real64) + hdel * real(dir_sp(kd + 1 + ii - jj, jj), real64)
        end do
      end do
    end if
  end subroutine band_perturb_dp

  subroutine align_eigpairs_to_ref64(nin, ldzin, z_ref, w, z)
    integer, intent(in) :: nin, ldzin
    real(real64), intent(in) :: z_ref(ldzin, nin)
    real(real64), intent(inout) :: w(nin), z(ldzin, nin)
    integer :: best_perm(nin), perm(nin), k
    logical :: used(nin)
    real(real64) :: best_score, wtmp(nin), ztmp(ldzin, nin)

    if (nin < 1) return
    best_score = -1.0d30
    used = .false.
    call perm_search_eigen64(1, nin, ldzin, z_ref, z, used, perm, best_perm, best_score, 0.0d0)
    do k = 1, nin
      wtmp(k) = w(best_perm(k))
      ztmp(:, k) = z(:, best_perm(k))
    end do
    w = wtmp
    z = ztmp
  end subroutine align_eigpairs_to_ref64

  recursive subroutine perm_search_eigen64(depth, nin, ldzin, z_ref, z_tgt, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, nin, ldzin
    real(real64), intent(in) :: z_ref(ldzin, nin), z_tgt(ldzin, nin)
    logical, intent(inout) :: used(nin)
    integer, intent(inout) :: perm(nin), best_perm(nin)
    real(real64), intent(inout) :: best_score
    real(real64), intent(in) :: cur_score
    integer :: j, ii
    real(real64) :: ov

    if (depth > nin) then
      if (cur_score > best_score) then
        best_score = cur_score
        best_perm = perm
      end if
      return
    end if

    do j = 1, nin
      if (used(j)) cycle
      ov = 0.0d0
      do ii = 1, n
        ov = ov + z_ref(ii, depth) * z_tgt(ii, j)
      end do
      used(j) = .true.
      perm(depth) = j
      call perm_search_eigen64(depth + 1, nin, ldzin, z_ref, z_tgt, used, perm, best_perm, best_score, &
          cur_score + abs(ov))
      used(j) = .false.
    end do
  end subroutine perm_search_eigen64

end program test_ssbevd_bv
