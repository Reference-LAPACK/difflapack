! ZHPEVX reverse_vector: strict (n_trials, n_checked, RNG sync), RANGE=A, JOBZ=V; no STOP.
program test_zhpevx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_packed_zp
  implicit none

  external :: zhpevx, zhpevx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n
  integer, parameter :: np = n * (n + 1) / 2
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3

  character :: jobz, range, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, idir, it, n_checked

  integer :: info, m, m_b, m_plus, m_minus, il, iu
  double precision :: vl, vu, abstol

  complex*16 :: ap(np)
  complex*16 :: apbar(ndir, np)
  double precision :: w(n)
  complex*16 :: z(ldz, n), z_b(ldz, n)

  double precision :: wd(n)
  complex*16 :: zd(ldz, n)
  double precision :: wd_mv(ndir, n)
  complex*16 :: zd_mv(ndir, ldz, n)

  complex*16 :: ap_orig(np), ap_dir_full(ndir, np), ap_plus(np), ap_minus(np)
  double precision :: w_orig(n)
  complex*16 :: z_orig(ldz, n)

  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)

  complex*16 :: work(2 * n), workd(ndir, 2 * n)
  double precision :: rwork(7 * n), rworkd(ndir, 7 * n)
  integer :: iwork(5 * n), ifail(n)

  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: fail_tol = 1.0d-4
  double precision :: vjp_ad, vjp_fd, dw, rel_err, max_rel_err
  complex*16 :: dz
  double precision :: abs_error, abs_reference
  double precision :: rval1(1), rval2(1)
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
    write (*, *) 'Testing ZHPEVX reverse_vector with UPLO=', uplo
    write (*, *) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/1720, MOD(1624+(42 + uplo_idx)*7, 4096), MOD(3701+(42 + uplo_idx)*13, 4096), 2*MOD(580+(42 + uplo_idx)*19, 2048)+1/)

    do k = 1, np
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      ap_orig(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.1d0)
    end do
    call make_well_separated_packed_zp(ap_orig, n, uplo)

    ap_dir_full = (0.0d0, 0.0d0)
    do idir = 1, ndir
      do k = 1, np
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        ap_dir_full(idir, k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.2d0)
      end do
    end do

    k = 1
    if (uplo == 'L') then
      do i = 1, n
        ap_orig(k) = dcmplx(dble(ap_orig(k)), 0.0d0)
        do idir = 1, ndir
          ap_dir_full(idir, k) = dcmplx(dble(ap_dir_full(idir, k)), 0.0d0)
        end do
        k = k + (n - i + 1)
      end do
    else
      do i = 1, n
        ap_orig(k) = dcmplx(dble(ap_orig(k)), 0.0d0)
        do idir = 1, ndir
          ap_dir_full(idir, k) = dcmplx(dble(ap_dir_full(idir, k)), 0.0d0)
        end do
        k = k + i + 1
      end do
    end if

    ap = ap_orig
    call zhpevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': ZHPEVX primal info = ', info
    else if (m /= n) then
      write (*, *) 'SKIP UPLO=', uplo, ': ZHPEVX primal m/=n', m, n
    else if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        zd(i, j) = dcmplx(rval1(1), rval2(1))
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
            zd(i, j) = dcmplx(2.0d0 * dble(zd(i, j)) - 1.0d0, 2.0d0 * aimag(zd(i, j)) - 1.0d0)
          end do
        end do
      else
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
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      ap = ap_orig
      apbar = (0.0d0, 0.0d0)
      work = (0.0d0, 0.0d0)
      workd = (0.0d0, 0.0d0)
      rworkd = 0.0d0
      call zhpevx_bv(jobz, range, uplo, n, ap, apbar, vl, vu, il, iu, abstol, m_b, w, wd_mv, z_b, zd_mv, ldz, work, workd, &
                     2 * n, rwork, rworkd, iwork, ifail, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        vjp_ad = 0.0d0
        do k = 1, np
          vjp_ad = vjp_ad + dble(conjg(ap_dir_full(idir, k)) * apbar(idir, k))
        end do

        ap_plus = ap_orig + h * ap_dir_full(idir, :)
        ap_minus = ap_orig - h * ap_dir_full(idir, :)

        ap = ap_plus
        call zhpevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m_plus, w_plus, z_plus, ldz, work, rwork, iwork, ifail, info)
        if (info /= 0 .or. m_plus /= n) cycle
        ap = ap_minus
        call zhpevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m_minus, w_minus, z_minus, ldz, work, rwork, iwork, ifail, info)
        if (info /= 0 .or. m_minus /= n) cycle
        call align_eigenvector_phases(n, z_orig, ldz, z_plus, ldz)
        call align_eigenvector_phases(n, z_orig, ldz, z_minus, ldz)

        vjp_fd = 0.0d0
        do i = 1, n
          dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
          vjp_fd = vjp_fd + wd(i) * dw
        end do
        do j = 1, n
          do i = 1, n
            dz = (z_plus(i, j) - z_minus(i, j)) / (2.0d0 * h)
            vjp_fd = vjp_fd + dble(conjg(zd(i, j)) * dz)
          end do
        end do

        abs_error = abs(vjp_fd - vjp_ad)
        abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
        rel_err = abs_error / abs_reference
        if (rel_err /= rel_err) cycle
        max_rel_err = max(max_rel_err, rel_err)
        write (*, *) '  UPLO=', uplo, ' it=', it, ' idir=', idir, ' rel_err=', rel_err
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

  write (*, *) '========================================'
  if (suite_all) then
    write (*, *) 'PASS (ZHPEVX reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (ZHPEVX reverse_vector)'
  end if
  write (*, *) '========================================'

contains

  subroutine align_eigenvector_phases(n_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, ldz_ref, ldz_target
    complex*16, intent(in) :: z_ref(ldz_ref, *)
    complex*16, intent(inout) :: z_target(ldz_target, *)
    integer :: j_loc, i_loc
    complex*16 :: dot, ph
    do j_loc = 1, n_in
      dot = (0.0d0, 0.0d0)
      do i_loc = 1, n_in
        dot = dot + conjg(z_ref(i_loc, j_loc)) * z_target(i_loc, j_loc)
      end do
      if (abs(dot) > 0.0d0) then
        ph = conjg(dot) / abs(dot)
        z_target(1:n_in, j_loc) = z_target(1:n_in, j_loc) * ph
      end if
    end do
  end subroutine align_eigenvector_phases

end program test_zhpevx_bv
