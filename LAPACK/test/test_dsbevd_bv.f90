! DSBEVD reverse_vector: strict (n_trials, w_b/z_b, n_checked, RNG sync), JOBZ=V; no STOP.
program test_dsbevd_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dsbevd, dsbevd_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, idir, it, n_checked, m

  integer :: info, lwork, liwork
  double precision :: ab(ldab, n), w(n), w_b(n), z(ldz, n), z_b(ldz, n)
  double precision, allocatable :: work(:), workd(:, :)
  integer, allocatable :: iwork(:)

  double precision :: wd(n), zd(ldz, n)
  double precision :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)
  double precision :: abd(ndir, ldab, n)

  double precision :: ab_orig(ldab, n)
  double precision :: w_orig(n), z_orig(ldz, n)
  double precision :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)
  double precision :: ab_dir_full(ndir, ldab, n), ab_plus(ldab, n), ab_minus(ldab, n)

  double precision, parameter :: h = 1.0d-6
  double precision :: vjp_ad, vjp_fd, dw, dz, dp
  double precision :: abs_error, abs_reference, relative_error, max_rel_err
  double precision, parameter :: fail_tol = 1.0d-4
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
  call dsbevd(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  uplo = 'U'
  lwork = -1
  liwork = -1
  call dsbevd(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(lwork, max(1, int(work(1))))
  liwork = max(liwork, max(1, iwork(1)))
  deallocate(work, iwork)
  allocate(work(lwork), workd(ndir, lwork), iwork(liwork))

  suite_all = .true.
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write (*, *) '========================================'
    write (*, *) 'Testing DSBEVD reverse_vector with UPLO=', uplo
    write (*, *) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/3832, MOD(3338+(42 + uplo_idx)*7, 4096), MOD(3124+(42 + uplo_idx)*13, 4096), 2*MOD(386+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = 0.0d0
    do j = 1, n
      do i = 1, ldab
        call dlarnv(1, iseed, 1, ab_orig(i, j))
        ab_orig(i, j) = (ab_orig(i, j) * 2.0d0 - 1.0d0) * 0.1d0
      end do
      if (uplo == 'L') then
        ab_orig(1, j) = dble(j)
      else
        ab_orig(kd + 1, j) = dble(j)
      end if
    end do

    ab_dir_full = 0.0d0
    do idir = 1, ndir
      do j = 1, n
        do i = 1, ldab
          call dlarnv(1, iseed, 1, ab_dir_full(idir, i, j))
          ab_dir_full(idir, i, j) = (ab_dir_full(idir, i, j) * 2.0d0 - 1.0d0) * 0.2d0
        end do
      end do
    end do

    ab = ab_orig
    call dsbevd(jobz, uplo, n, kd, ab, ldab, w_orig, z_orig, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': DSBEVD primal info = ', info
    else if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    ! Legacy drew wd and zd before trials; consume RNG in the same order.
    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, zd(i, j))
      end do
    end do

    max_rel_err = 0.0d0
    n_checked = 0
    do it = 1, n_trials
      if (it == 1) then
        do i = 1, n
          wd(i) = wd(i) * 2.0d0 - 1.0d0
        end do
        do j = 1, n
          do i = 1, n
            zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
          end do
        end do
      else
        do i = 1, n
          call dlarnv(1, iseed, 1, wd(i))
          wd(i) = wd(i) * 2.0d0 - 1.0d0
        end do
        do j = 1, n
          do i = 1, n
            call dlarnv(1, iseed, 1, zd(i, j))
            zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
          end do
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      ab = ab_orig
      abd = 0.0d0
      work = 0.0d0
      workd = 0.0d0
      call dsbevd_bv(jobz, uplo, n, kd, ab, abd, ldab, w_b, wd_mv, z_b, zd_mv, ldz, work, workd, lwork, iwork, liwork, info, &
           ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        call check_one_direction(idir, fd_ok, relative_error)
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
    write (*, *) 'PASS (DSBEVD reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (DSBEVD reverse_vector)'
  end if

  deallocate(work, workd, iwork)

contains

  subroutine check_one_direction(idir, ok, rel_out)
    integer, intent(in) :: idir
    logical, intent(out) :: ok
    double precision, intent(out) :: rel_out
    integer :: ii, jj

    ok = .false.
    rel_out = 0.0d0

    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          vjp_ad = vjp_ad + ab_dir_full(idir, 1 + ii - jj, jj) * abd(idir, 1 + ii - jj, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          vjp_ad = vjp_ad + ab_dir_full(idir, kd + 1 + ii - jj, jj) * abd(idir, kd + 1 + ii - jj, jj)
        end do
      end do
    end if

    ab_plus = ab_orig + h * ab_dir_full(idir, :, :)
    ab_minus = ab_orig - h * ab_dir_full(idir, :, :)

    call dsbevd(jobz, uplo, n, kd, ab_plus, ldab, w_plus, z_plus, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) return
    call dsbevd(jobz, uplo, n, kd, ab_minus, ldab, w_minus, z_minus, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) return

    do jj = 1, n
      dp = 0.0d0
      do ii = 1, n
        dp = dp + z_plus(ii, jj) * z_orig(ii, jj)
      end do
      if (dp < 0.0d0) z_plus(:, jj) = -z_plus(:, jj)
      dp = 0.0d0
      do ii = 1, n
        dp = dp + z_minus(ii, jj) * z_orig(ii, jj)
      end do
      if (dp < 0.0d0) z_minus(:, jj) = -z_minus(:, jj)
    end do

    vjp_fd = 0.0d0
    do ii = 1, n
      dw = (w_plus(ii) - w_minus(ii)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(ii) * dw
    end do
    do jj = 1, n
      do ii = 1, n
        dz = (z_plus(ii, jj) - z_minus(ii, jj)) / (2.0d0 * h)
        vjp_fd = vjp_fd + zd(ii, jj) * dz
      end do
    end do

    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) return
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    rel_out = relative_error
    ok = .true.
  end subroutine check_one_direction

end program test_dsbevd_bv
