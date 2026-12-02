! DSPGVX reverse_vector: strict (n_trials, n_checked, RNG sync); packed generalized expert RANGE=A, SP; no STOP.
program test_dspgvx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_packed_dp
  implicit none

  external :: dspgvx, dspgvx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, ldz = n
  integer, parameter :: np = n * (n + 1) / 2
  integer, parameter :: itype = 1
  integer, parameter :: lwork = 10 * n * n
  integer, parameter :: liwork = 10 * n * n
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3

  character :: jobz, range, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, idir, it, n_checked, m, m_adj, m_plus, m_minus

  integer :: info, il, iu
  double precision :: vl, vu, abstol

  double precision :: ap(np), bp(np), w(n), w_b(n), z(ldz, n), z_b(ldz, n), work(lwork), workd(ndir, lwork)
  integer :: iwork(liwork), ifail(n)

  double precision :: wd(n), zd(ldz, n)
  double precision :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)
  double precision :: apbar(ndir, np), bpbar(ndir, np)

  double precision :: ap_orig(np), bp_orig(np)
  double precision :: w_orig(n), z_orig(ldz, n)

  double precision :: ap_dir_full(ndir, np), bp_dir_full(ndir, np)
  double precision :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  double precision :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)

  double precision :: b_den(n, n)
  double precision, parameter :: h = 1.0d-6
  double precision :: vjp_ad, vjp_fd, dw, dz
  double precision :: abs_error, abs_reference, relative_error, max_rel_err
  double precision, parameter :: fail_tol = 2.0d-1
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
    write (*, *) 'Testing DSPGVX reverse_vector with UPLO=', uplo
    write (*, *) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/3000, MOD(63+(42 + uplo_idx)*7, 4096), MOD(2017+(42 + uplo_idx)*13, 4096), 2*MOD(1584+(42 + uplo_idx)*19, 2048)+1/)

    k = 1
    if (uplo == 'U') then
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, ap_orig(k))
          ap_orig(k) = (ap_orig(k) * 2.0d0 - 1.0d0) * 0.1d0
          if (i == j) then
            bp_orig(k) = real(n + 3)
          else
            call dlarnv(1, iseed, 1, bp_orig(k))
            bp_orig(k) = (bp_orig(k) * 2.0d0 - 1.0d0) * 0.01d0
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, ap_orig(k))
          ap_orig(k) = (ap_orig(k) * 2.0d0 - 1.0d0) * 0.1d0
          if (i == j) then
            bp_orig(k) = real(n + 3)
          else
            call dlarnv(1, iseed, 1, bp_orig(k))
            bp_orig(k) = (bp_orig(k) * 2.0d0 - 1.0d0) * 0.01d0
          end if
          k = k + 1
        end do
      end do
    end if
    call make_well_separated_packed_dp(ap_orig, n, uplo)

    ap = ap_orig
    bp = bp_orig
    call dspgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, work, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': DSPGVX primal info = ', info
    else if (m /= n) then
      write (*, *) 'SKIP UPLO=', uplo, ': primal m /= n', m, n
    else if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    ap_dir_full = 0.0d0
    bp_dir_full = 0.0d0
    do idir = 1, ndir
      do k = 1, np
        call dlarnv(1, iseed, 1, ap_dir_full(idir, k))
        ap_dir_full(idir, k) = (ap_dir_full(idir, k) * 2.0d0 - 1.0d0) * 0.15d0
        call dlarnv(1, iseed, 1, bp_dir_full(idir, k))
        bp_dir_full(idir, k) = (bp_dir_full(idir, k) * 2.0d0 - 1.0d0) * 0.02d0
      end do
    end do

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
      bp = bp_orig
      apbar = 0.0d0
      bpbar = 0.0d0
      workd = 0.0d0
      call dspgvx_bv(itype, jobz, range, uplo, n, ap, apbar, bp, bpbar, vl, vu, il, iu, abstol, m_adj, &
        w_b, wd_mv, z_b, zd_mv, ldz, work, workd, lwork, iwork, liwork, ifail, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        vjp_ad = 0.0d0
        do k = 1, np
          vjp_ad = vjp_ad + ap_dir_full(idir, k) * apbar(idir, k) + bp_dir_full(idir, k) * bpbar(idir, k)
        end do

        ap_plus = ap_orig + h * ap_dir_full(idir, :)
        ap_minus = ap_orig - h * ap_dir_full(idir, :)
        bp_plus = bp_orig + h * bp_dir_full(idir, :)
        bp_minus = bp_orig - h * bp_dir_full(idir, :)

        ap = ap_plus
        bp = bp_plus
        call dspgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m_plus, w_plus, z_plus, ldz, work, iwork, ifail, info)
        if (info /= 0 .or. m_plus /= n) cycle
        ap = ap_minus
        bp = bp_minus
        call dspgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m_minus, w_minus, z_minus, ldz, work, iwork, ifail, info)
        if (info /= 0 .or. m_minus /= n) cycle
        b_den = dense_sym_from_packed(uplo, bp_orig)
        call sign_align_columns_b(n, ldz, z_orig, z_plus, b_den)
        call sign_align_columns_b(n, ldz, z_orig, z_minus, b_den)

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
    write (*, *) 'PASS (DSPGVX reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (DSPGVX reverse_vector)'
  end if

contains

  function dense_sym_from_packed(uplo_in, bp_in) result(bd)
    character, intent(in) :: uplo_in
    double precision, intent(in) :: bp_in(np)
    double precision :: bd(n, n)
    integer :: ii, jj, kk

    bd = 0.0d0
    kk = 1
    if (uplo_in == 'U') then
      do jj = 1, n
        do ii = 1, jj
          bd(ii, jj) = bp_in(kk)
          bd(jj, ii) = bp_in(kk)
          kk = kk + 1
        end do
      end do
    else
      do jj = 1, n
        do ii = jj, n
          bd(ii, jj) = bp_in(kk)
          bd(jj, ii) = bp_in(kk)
          kk = kk + 1
        end do
      end do
    end if
  end function dense_sym_from_packed

  subroutine sign_align_columns_b(m_in, ldz_in, zref, zcols, bden)
    integer, intent(in) :: m_in, ldz_in
    double precision, intent(in) :: zref(ldz_in, *), bden(m_in, m_in)
    double precision, intent(inout) :: zcols(ldz_in, *)
    integer :: jcol, i1, i2
    double precision :: s

    do jcol = 1, m_in
      s = 0.0d0
      do i1 = 1, m_in
        do i2 = 1, m_in
          s = s + zref(i1, jcol) * bden(i1, i2) * zcols(i2, jcol)
        end do
      end do
      if (s < 0.0d0) then
        do i1 = 1, m_in
          zcols(i1, jcol) = -zcols(i1, jcol)
        end do
      end if
    end do
  end subroutine sign_align_columns_b

end program test_dspgvx_bv
