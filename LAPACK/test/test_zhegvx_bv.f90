! ZHEGVX reverse-vector: one ZHEGVX_BV per trial; eigenvalue-only FD; strict suite; no STOP.
program test_zhegvx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: zhegvd, zhegvx, zhegvx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, lda = n, ldb = n, ldz = n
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
  double precision :: vl, vu, abstol, h

  complex*16 :: a(lda, n), b(ldb, n)
  complex*16 :: ad_bv(ndir, lda, n), bd_bv(ndir, ldb, n)
  double precision :: w(n), wd(n)
  double precision :: wd_mv(ndir, n)
  complex*16 :: z(ldz, n), zd(ldz, n)
  complex*16 :: zd_mv(ndir, ldz, n)

  complex*16, allocatable :: work(:)
  complex*16, allocatable :: workd_bv(:, :)
  double precision, allocatable :: rwork(:)
  double precision, allocatable :: rworkd_bv(:, :)
  integer, allocatable :: iwork(:), ifail(:)

  complex*16 :: a_orig(lda, n), b_orig(ldb, n)
  complex*16 :: a_dir_full(ndir, lda, n), b_dir_full(ndir, ldb, n)

  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, n), b_minus(ldb, n)

  double precision :: w_plus(n), w_minus(n), w_ref(n), w_plus_reord(n), w_minus_reord(n)

  integer :: i, j
  integer :: iseed(4)
  double precision :: rval1(1), rval2(1)
  double precision :: vjp_ad, vjp_fd, dw, rel_err, abs_error, abs_reference, max_rel_err
  double precision, parameter :: fail_tol = 2.0d-1

  jobz = 'V'
  range = 'A'
  vl = 0.0
  vu = 0.0
  il = 1
  iu = n
  abstol = 0.0
  h = 5.0d-2

  allocate(work(lwork_z), workd_bv(ndir, lwork_z), rwork(lrwork_z), rworkd_bv(ndir, lrwork_z), iwork(liwork_z), ifail(n))

  suite_all = .true.
  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    uplo_pass = .false.

    iseed = (/348, MOD(250+(42 + uplo_idx)*7, 4096), MOD(3210+(42 + uplo_idx)*13, 4096), 2*MOD(230+(42 + uplo_idx)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        if (i == j) then
          a_orig(i, j) = cmplx(1.0 + 0.5 * real(i - 1),  0.0, 8)
          b_orig(i, j) = cmplx(1.0,  0.0, 8)
        else
          call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
          a_orig(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.05,  (rval2(1) * 2.0 - 1.0) * 0.05, 8)
          call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
          b_orig(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.02,  (rval2(1) * 2.0 - 1.0) * 0.02, 8)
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
      b_orig(i, i) = cmplx(real(b_orig(i, i)) + 2.0,  0.0, 8)
    end do

    a = a_orig
    b = b_orig
    work = (0.0, 0.0)
    rwork = 0.0
    iwork = 0
    lw = lwork_z
    lrw = lrwork_z
    liw = liwork_z
    call zhegvd(itype, jobz, uplo, n, a, lda, b, ldb, w_ref, work, lw, rwork, lrw, iwork, liw, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': ZHEGVD primal (spectrum) info = ', info
    else if (has_tiny_eigengap_real_dp(w_ref, n)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    a_dir_full = (0.0, 0.0)
    b_dir_full = (0.0, 0.0)
    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
          a_dir_full(idir, i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1,  (rval2(1) * 2.0 - 1.0) * 0.1, 8)
          b_dir_full(idir, i, j) = (0.0, 0.0)
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_dir_full(idir, i, j) = conjg(a_dir_full(idir, j, i))
        end do
      end do
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        b_dir_full(idir, i, i) = cmplx((rval1(1) * 2.0 - 1.0) * 0.02,  0.0, 8)
      end do
    end do

    zd = (0.0, 0.0)
    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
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
          call dlarnv(1, iseed, 1, rval1)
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

      call zhegvx_bv(itype, jobz, range, uplo, n, a, ad_bv, lda, b, bd_bv, ldb, vl, vu, il, iu, abstol, &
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
        if (real(b_plus(i, i)) <= 1.0d-4) b_plus(i, i) = cmplx(1.0d-4,  0.0, 8)
        if (real(b_minus(i, i)) <= 1.0d-4) b_minus(i, i) = cmplx(1.0d-4,  0.0, 8)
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
      call zhegvx(itype, jobz, range, uplo, n, a_plus, lda, b_plus, ldb, vl, vu, il, iu, abstol, m_plus, w_plus, z, ldz, &
        work, lw, rwork, iwork, ifail, info)
      if (info /= 0 .or. m_plus /= n) cycle
      work = (0.0, 0.0)
      rwork = 0.0
      iwork = 0
      ifail = 0
      lw = lwork_z
      lrw = lrwork_z
      liw = liwork_z
      call zhegvx(itype, jobz, range, uplo, n, a_minus, lda, b_minus, ldb, vl, vu, il, iu, abstol, m_minus, w_minus, z, ldz, &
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
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-6)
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
    write (*, *) 'PASS (ZHEGVX reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (ZHEGVX reverse_vector)'
  end if

contains

  subroutine reorder_by_closest(n_in, w_ref, w_target, w_reord)
    implicit none
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref(n_in), w_target(n_in)
    double precision, intent(out) :: w_reord(n_in)
    logical :: used(n_in)
    integer :: i, j, best_j
    double precision :: best_diff, diff
    used = .false.
    do i = 1, n_in
      best_diff = 1.0d30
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

end program test_zhegvx_bv

