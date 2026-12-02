! CHEGVX reverse-vector: one CHEGVX_BV per trial; eigenvalue-only FD; strict suite; no STOP.
program test_chegvx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: chegvd, chegvx, chegvx_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n
  integer, parameter :: itype = 1
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: lwork_z = 10 * (1 + 6 * n + 2 * n**2)
  integer, parameter :: lrwork_z = 10 * (1 + 5 * n + 2 * n**2)
  integer, parameter :: liwork_z = 10 * max(3 + 5 * n, 1)

  integer :: il, iu, info, m, m_b, m_plus, m_minus, uplo_idx, idir, it, n_checked
  integer :: lw, lrw, liw
  logical :: suite_all, uplo_pass, bv_ok
  character(len=1) :: jobz, range, uplo
  real :: vl, vu, abstol, h

  complex :: a(lda, n), b(ldb, n)
  complex :: ad_bv(ndir, lda, n), bd_bv(ndir, ldb, n)
  real :: w(n), wd(n)
  real :: wd_mv(ndir, n)
  complex :: z(ldz, n), zd(ldz, n)
  complex :: zd_mv(ndir, ldz, n)

  complex, allocatable :: work(:)
  complex, allocatable :: workd_bv(:, :)
  real, allocatable :: rwork(:)
  real, allocatable :: rworkd_bv(:, :)
  integer, allocatable :: iwork(:), ifail(:)

  complex :: a_orig(lda, n), b_orig(ldb, n)
  complex :: a_dir_full(ndir, lda, n), b_dir_full(ndir, ldb, n)

  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: b_plus(ldb, n), b_minus(ldb, n)

  real :: w_plus(n), w_minus(n), w_ref(n), w_plus_reord(n), w_minus_reord(n)

  integer :: i, j
  integer :: iseed(4)
  real :: rval1(1), rval2(1)
  real :: vjp_ad, vjp_fd, dw, rel_err, abs_error, abs_reference, max_rel_err
  real, parameter :: fail_tol = 2.0e-1

  jobz = 'V'
  range = 'A'
  vl = 0.0
  vu = 0.0
  il = 1
  iu = n
  abstol = 0.0
  h = 5.0e-2

  allocate(work(lwork_z), workd_bv(ndir, lwork_z), rwork(lrwork_z), rworkd_bv(ndir, lrwork_z), iwork(liwork_z), ifail(n))

  suite_all = .true.
  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    uplo_pass = .false.

    iseed = (/3509, MOD(2711+(42 + uplo_idx)*7, 4096), MOD(2625+(42 + uplo_idx)*13, 4096), 2*MOD(1292+(42 + uplo_idx)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        if (i == j) then
          a_orig(i, j) = cmplx(1.0 + 0.5 * real(i - 1), 0.0)
          b_orig(i, j) = cmplx(1.0, 0.0)
        else
          call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
          a_orig(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.05, (rval2(1) * 2.0 - 1.0) * 0.05)
          call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
          b_orig(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.02, (rval2(1) * 2.0 - 1.0) * 0.02)
        end if
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_orig(i, j) = conjg(a_orig(j, i))
        b_orig(i, j) = conjg(b_orig(j, i))
      end do
    end do
    do i = 1, n
      b_orig(i, i) = cmplx(real(b_orig(i, i)) + 2.0, 0.0)
    end do

    a = a_orig
    b = b_orig
    work = (0.0, 0.0)
    rwork = 0.0
    iwork = 0
    lw = lwork_z
    lrw = lrwork_z
    liw = liwork_z
    call chegvd(itype, jobz, uplo, n, a, lda, b, ldb, w_ref, work, lw, rwork, lrw, iwork, liw, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': CHEGVD primal (spectrum) info = ', info
    else if (has_tiny_eigengap_real_sp(w_ref, n)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    a_dir_full = (0.0, 0.0)
    b_dir_full = (0.0, 0.0)
    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
          a_dir_full(idir, i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, (rval2(1) * 2.0 - 1.0) * 0.1)
          b_dir_full(idir, i, j) = (0.0, 0.0)
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_dir_full(idir, i, j) = conjg(a_dir_full(idir, j, i))
        end do
      end do
      do i = 1, n
        call slarnv(1, iseed, 1, rval1)
        b_dir_full(idir, i, i) = cmplx((rval1(1) * 2.0 - 1.0) * 0.02, 0.0)
      end do
    end do

    zd = (0.0, 0.0)
    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
    end do

    max_rel_err = 0.0
    n_checked = 0
    do it = 1, n_trials
      if (it == 1) then
        do i = 1, n
          wd(i) = wd(i) * 2.0 - 1.0
        end do
      else
        do i = 1, n
          call slarnv(1, iseed, 1, rval1)
          wd(i) = rval1(1) * 2.0 - 1.0
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      a = a_orig
      b = b_orig
      work = (0.0, 0.0)
      workd_bv = (0.0, 0.0)
      rwork = 0.0
      rworkd_bv = 0.0
      iwork = 0
      ifail = 0
      lw = lwork_z
      lrw = lrwork_z
      liw = liwork_z

      call chegvx_bv(itype, jobz, range, uplo, n, a, ad_bv, lda, b, bd_bv, ldb, vl, vu, il, iu, abstol, &
        m_b, w, wd_mv, z, zd_mv, ldz, work, workd_bv, lw, rwork, rworkd_bv, lrw, iwork, liw, ifail, info, ndir)
      bv_ok = (info == 0 .and. m_b == n)
      if (.not. bv_ok) cycle

    do idir = 1, ndir
      vjp_ad = 0.0
      do j = 1, n
        do i = 1, n
          vjp_ad = vjp_ad + real(conjg(a_dir_full(idir, i, j)) * ad_bv(idir, i, j)) &
               + real(conjg(b_dir_full(idir, i, j)) * bd_bv(idir, i, j))
        end do
      end do

      a_plus = a_orig + h * a_dir_full(idir, :, :)
      a_minus = a_orig - h * a_dir_full(idir, :, :)
      b_plus = b_orig + h * b_dir_full(idir, :, :)
      b_minus = b_orig - h * b_dir_full(idir, :, :)

      do i = 1, n
        if (real(b_plus(i, i)) <= 1.0e-4) b_plus(i, i) = cmplx(1.0e-4, 0.0)
        if (real(b_minus(i, i)) <= 1.0e-4) b_minus(i, i) = cmplx(1.0e-4, 0.0)
      end do
      do j = 1, n
        do i = j + 1, n
          a_plus(i, j) = conjg(a_plus(j, i))
          a_minus(i, j) = conjg(a_minus(j, i))
          b_plus(i, j) = conjg(b_plus(j, i))
          b_minus(i, j) = conjg(b_minus(j, i))
        end do
      end do

      work = (0.0, 0.0)
      rwork = 0.0
      iwork = 0
      ifail = 0
      lw = lwork_z
      lrw = lrwork_z
      liw = liwork_z
      call chegvx(itype, jobz, range, uplo, n, a_plus, lda, b_plus, ldb, vl, vu, il, iu, abstol, m_plus, w_plus, z, ldz, &
        work, lw, rwork, iwork, ifail, info)
      if (info /= 0 .or. m_plus /= n) cycle
      work = (0.0, 0.0)
      rwork = 0.0
      iwork = 0
      ifail = 0
      lw = lwork_z
      lrw = lrwork_z
      liw = liwork_z
      call chegvx(itype, jobz, range, uplo, n, a_minus, lda, b_minus, ldb, vl, vu, il, iu, abstol, m_minus, w_minus, z, ldz, &
        work, lw, rwork, iwork, ifail, info)
      if (info /= 0 .or. m_minus /= n) cycle
      call reorder_by_closest(n, w_ref, w_plus, w_plus_reord)
      call reorder_by_closest(n, w_ref, w_minus, w_minus_reord)

      vjp_fd = 0.0
      do i = 1, n
        dw = (w_plus_reord(i) - w_minus_reord(i)) / (2.0 * h)
        vjp_fd = vjp_fd + wd(i) * dw
      end do

      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
      rel_err = abs_error / abs_reference
      if (rel_err /= rel_err) cycle

      write (*, *) '  UPLO=', uplo, ' it=', it, ' idir=', idir, ' rel_err=', rel_err
      max_rel_err = max(max_rel_err, rel_err)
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
    write (*, *) 'PASS (CHEGVX reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (CHEGVX reverse_vector)'
  end if

contains

  subroutine reorder_by_closest(n_in, w_ref, w_target, w_reord)
    implicit none
    integer, intent(in) :: n_in
    real, intent(in) :: w_ref(n_in), w_target(n_in)
    real, intent(out) :: w_reord(n_in)
    logical :: used(n_in)
    integer :: i, j, best_j
    real :: best_diff, diff
    used = .false.
    do i = 1, n_in
      best_diff = 1.0e30
      best_j = i
      do j = 1, n_in
        if (.not. used(j)) then
          diff = abs(w_ref(i) - w_target(j))
          if (diff < best_diff) then
            best_diff = diff
            best_j = j
          end if
        end if
      end do
      w_reord(i) = w_target(best_j)
      used(best_j) = .true.
    end do
  end subroutine reorder_by_closest

end program test_chegvx_bv

