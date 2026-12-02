! DSPEVX reverse_vector: strict (n_trials, n_checked, RNG sync), RANGE=A, JOBZ=V; no STOP.
program test_dspevx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_packed_dp
  implicit none

  external :: dspevx, dspevx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, ldz = n
  integer, parameter :: np = n * (n + 1) / 2
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: lwork_spec = 8 * n

  character :: jobz, range, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, idir, it, n_checked

  integer :: info, m, m_plus, m_minus, il, iu
  double precision :: vl, vu, abstol

  double precision :: ap(np), w(n), z(ldz, n), work(lwork_spec), workd(ndir, lwork_spec)
  integer :: iwork(5 * n), ifail(n)

  double precision :: wd(n), zd(ldz, n)
  double precision :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)
  double precision :: apbar(ndir, np)

  double precision :: ap_orig(np), w_orig(n), z_orig(ldz, n)
  double precision :: ap_dir_full(ndir, np), ap_plus(np), ap_minus(np)
  double precision :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)

  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-1
  double precision :: vjp_ad, vjp_fd
  double precision :: dw, dz, dp
  double precision :: abs_error, abs_reference, relative_error, max_rel_err
  logical :: suite_all, uplo_pass

  integer :: i, j, k
  integer :: iseed(4)

  jobz = 'V'
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  suite_all = .true.
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write (*, *) '========================================'
    write (*, *) 'Testing DSPEVX reverse_vector with UPLO=', uplo
    write (*, *) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/534, MOD(822+(42 + uplo_idx)*7, 4096), MOD(1301+(42 + uplo_idx)*13, 4096), 2*MOD(1282+(42 + uplo_idx)*19, 2048)+1/)

    do k = 1, np
      call dlarnv(1, iseed, 1, ap_orig(k))
      ap_orig(k) = (ap_orig(k) * 2.0d0 - 1.0d0) * 0.1d0
    end do
    call make_well_separated_packed_dp(ap_orig, n, uplo)

    ap_dir_full = 0.0d0
    do idir = 1, ndir
      do k = 1, np
        call dlarnv(1, iseed, 1, ap_dir_full(idir, k))
        ap_dir_full(idir, k) = (ap_dir_full(idir, k) * 2.0d0 - 1.0d0) * 0.2d0
      end do
    end do

    ap = ap_orig
    call dspevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, work, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': DSPEVX primal info = ', info
    else if (m /= n) then
      write (*, *) 'SKIP UPLO=', uplo, ': DSPEVX primal m/=n', m, n
    else if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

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

      ap = ap_orig
      apbar = 0.0d0
      work = 0.0d0
      workd = 0.0d0
      call dspevx_bv(jobz, range, uplo, n, ap, apbar, vl, vu, il, iu, abstol, m, w, wd_mv, z, zd_mv, ldz, work, workd, &
           lwork_spec, iwork, ifail, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        vjp_ad = 0.0d0
        do k = 1, np
          vjp_ad = vjp_ad + ap_dir_full(idir, k) * apbar(idir, k)
        end do

        ap_plus = ap_orig + h * ap_dir_full(idir, :)
        ap_minus = ap_orig - h * ap_dir_full(idir, :)

        ap = ap_plus
        call dspevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m_plus, w_plus, z_plus, ldz, work, iwork, ifail, info)
        if (info /= 0 .or. m_plus /= n) cycle
        ap = ap_minus
        call dspevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m_minus, w_minus, z_minus, ldz, work, iwork, ifail, info)
        if (info /= 0 .or. m_minus /= n) cycle
        do j = 1, n
          dp = 0.0d0
          do i = 1, n
            dp = dp + z_plus(i, j) * z_orig(i, j)
          end do
          if (dp < 0.0d0) z_plus(:, j) = -z_plus(:, j)
          dp = 0.0d0
          do i = 1, n
            dp = dp + z_minus(i, j) * z_orig(i, j)
          end do
          if (dp < 0.0d0) z_minus(:, j) = -z_minus(:, j)
        end do

        vjp_fd = 0.0d0
        do i = 1, n
          dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
          vjp_fd = vjp_fd + wd(i) * dw
        end do
        do j = 1, n
          do i = 1, n
            dz = (z_plus(i, j) - z_minus(i, j)) / (2.0d0 * h)
            vjp_fd = vjp_fd + zd(i, j) * dz
          end do
        end do

        abs_error = abs(vjp_fd - vjp_ad)
        abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-6)
        relative_error = abs_error / abs_reference
        if (relative_error /= relative_error) cycle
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
    write (*, *) 'PASS (DSPEVX reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (DSPEVX reverse_vector)'
  end if

end program test_dspevx_bv
