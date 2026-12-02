! DSYGVX reverse_vector: one DSYGVX_BV per trial; eigenvalue-only (zd=0), range='A'; no STOP.
program test_dsygvx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dsygvx, dsygvx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n, itype = 1
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  character :: jobz, range, uplo
  integer :: info, m, m_orig, i, j, uplo_idx, iseed(4), idir, it, n_checked
  integer :: lwork, lwork_l
  double precision :: vl, vu, abstol, h, r(1)
  double precision :: a(lda, n), b(ldb, n), w(n), wd(n), z(ldz, n), zd(ldz, n)
  double precision :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)
  double precision :: ad_bv(ndir, lda, n), bd_bv(ndir, ldb, n)
  double precision :: w_orig(n), w_b(n), z_b(ldz, n)
  double precision :: a0(lda, n), b0(ldb, n), adir(lda, n), bdir(ldb, n), ap(lda, n), am(lda, n), bp(ldb, n), bm(ldb, n)
  double precision :: adir_full(ndir, lda, n), bdir_full(ndir, ldb, n)
  double precision :: wp(n), wm(n), w_plus_r(n), w_minus_r(n)
  double precision :: vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err, max_rel_err
  double precision, parameter :: fail_tol = 1.0d-4
  logical :: fd_ok, suite_all, uplo_pass, bv_ok
  double precision, allocatable :: work(:)
  double precision, allocatable :: workd_bv(:, :)
  integer :: iwork(5 * n), ifail(n)

  jobz = 'V'
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  abstol = 0.0d0
  h = 1.0d-6
  zd = 0.0d0

  allocate(work(1))
  lwork = -1
  call dsygvx(itype, jobz, range, 'L', n, a, lda, b, ldb, vl, vu, 0, 0, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  lwork_l = max(1, int(work(1)))
  lwork = -1
  call dsygvx(itype, jobz, range, 'U', n, a, lda, b, ldb, vl, vu, 0, 0, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  lwork = max(lwork_l, max(1, int(work(1))))
  deallocate(work)
  allocate(work(lwork), workd_bv(ndir, lwork))

  suite_all = .true.
  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    uplo_pass = .false.

    iseed = (/1243, MOD(3897+(42 + uplo_idx)*7, 4096), MOD(1975+(42 + uplo_idx)*13, 4096), 2*MOD(152+(42 + uplo_idx)*19, 2048)+1/)

    a0 = 0.0d0
    b0 = 0.0d0
    do i = 1, n
      a0(i, i) = dble(i)
      b0(i, i) = dble(n + 3 + i)
    end do
    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, r)
          a0(i, j) = (r(1) * 2.0d0 - 1.0d0) * 0.1d0
          call dlarnv(1, iseed, 1, r)
          b0(i, j) = (r(1) * 2.0d0 - 1.0d0) * 0.08d0
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call dlarnv(1, iseed, 1, r)
          a0(i, j) = (r(1) * 2.0d0 - 1.0d0) * 0.1d0
          call dlarnv(1, iseed, 1, r)
          b0(i, j) = (r(1) * 2.0d0 - 1.0d0) * 0.08d0
        end do
      end do
    end if

    a = a0
    b = b0
    call dsygvx(itype, jobz, range, uplo, n, a, lda, b, ldb, vl, vu, 0, 0, abstol, m_orig, w_orig, z, ldz, work, lwork, &
        iwork, ifail, info)
    if (info /= 0 .or. m_orig /= n) then
      write (*, *) 'SKIP UPLO=', uplo, ': DSYGVX primal info or m/=n', info, m_orig
    else if (has_tiny_eigengap_real_dp(w_orig, n)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
    end do

    adir_full = 0.0d0
    bdir_full = 0.0d0
    do idir = 1, ndir
      if (uplo == 'L') then
        do j = 1, n
          do i = j + 1, n
            call dlarnv(1, iseed, 1, r)
            adir_full(idir, i, j) = (r(1) * 2.0d0 - 1.0d0) * 0.15d0
            call dlarnv(1, iseed, 1, r)
            bdir_full(idir, i, j) = (r(1) * 2.0d0 - 1.0d0) * 0.12d0
          end do
        end do
        do i = 1, n
          call dlarnv(1, iseed, 1, r)
          adir_full(idir, i, i) = (r(1) * 2.0d0 - 1.0d0) * 0.15d0
          call dlarnv(1, iseed, 1, r)
          bdir_full(idir, i, i) = (r(1) * 2.0d0 - 1.0d0) * 0.05d0
        end do
      else
        do j = 1, n
          do i = 1, j - 1
            call dlarnv(1, iseed, 1, r)
            adir_full(idir, i, j) = (r(1) * 2.0d0 - 1.0d0) * 0.15d0
            call dlarnv(1, iseed, 1, r)
            bdir_full(idir, i, j) = (r(1) * 2.0d0 - 1.0d0) * 0.12d0
          end do
        end do
        do i = 1, n
          call dlarnv(1, iseed, 1, r)
          adir_full(idir, i, i) = (r(1) * 2.0d0 - 1.0d0) * 0.15d0
          call dlarnv(1, iseed, 1, r)
          bdir_full(idir, i, i) = (r(1) * 2.0d0 - 1.0d0) * 0.05d0
        end do
      end if
    end do

    max_rel_err = 0.0d0
    n_checked = 0
    do it = 1, n_trials
      if (it == 1) then
        do i = 1, n
          wd(i) = wd(i) * 2.0d0 - 1.0d0
        end do
      else
        do i = 1, n
          call dlarnv(1, iseed, 1, wd(i))
          wd(i) = wd(i) * 2.0d0 - 1.0d0
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do
      a = a0
      b = b0
      work = 0.0d0
      workd_bv = 0.0d0
      call dsygvx_bv(itype, jobz, range, uplo, n, a, ad_bv, lda, b, bd_bv, ldb, vl, vu, 0, 0, abstol, m, w_b, wd_mv, z_b, &
           zd_mv, ldz, work, workd_bv, lwork, iwork, ifail, info, ndir)
      bv_ok = (info == 0 .and. m == n)
      if (.not. bv_ok) cycle

      do idir = 1, ndir
        call check_one_direction(idir, fd_ok, rel_err)
        if (.not. fd_ok) cycle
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

    end if

    if (.not. uplo_pass) suite_all = .false.
  end do

  if (suite_all) then
    write (*, *) 'PASS (DSYGVX reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (DSYGVX reverse_vector)'
  end if

  deallocate(work, workd_bv)

contains

  subroutine check_one_direction(idir, ok, rel_out)
    integer, intent(in) :: idir
    logical, intent(out) :: ok
    double precision, intent(out) :: rel_out

    ok = .false.
    rel_out = 0.0d0

    adir(:, :) = adir_full(idir, :, :)
    bdir(:, :) = bdir_full(idir, :, :)

    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          vjp_ad = vjp_ad + adir(i, j) * ad_bv(idir, i, j) + bdir(i, j) * bd_bv(idir, i, j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          vjp_ad = vjp_ad + adir(i, j) * ad_bv(idir, i, j) + bdir(i, j) * bd_bv(idir, i, j)
        end do
      end do
    end if

    ap = a0 + h * adir
    am = a0 - h * adir
    bp = b0 + h * bdir
    bm = b0 - h * bdir
    do i = 1, n
      if (bp(i, i) <= 0.1d0) bp(i, i) = 0.1d0
      if (bm(i, i) <= 0.1d0) bm(i, i) = 0.1d0
    end do

    call dsygvx(itype, jobz, range, uplo, n, ap, lda, bp, ldb, vl, vu, 0, 0, abstol, m, wp, z, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0 .or. m /= n) return
    call dsygvx(itype, jobz, range, uplo, n, am, lda, bm, ldb, vl, vu, 0, 0, abstol, m, wm, z, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0 .or. m /= n) return

    call reorder_by_closest(n, w_orig, wp, w_plus_r)
    call reorder_by_closest(n, w_orig, wm, w_minus_r)

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus_r(i) - w_minus_r(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do

    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) return
    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_out = abs_err / abs_ref
    ok = .true.
  end subroutine check_one_direction

  subroutine reorder_by_closest(n_in, w_ref_in, w_target_in, w_reord_out)
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref_in(n_in), w_target_in(n_in)
    double precision, intent(out) :: w_reord_out(n_in)
    logical :: used(n_in)
    integer :: ii, jj, best_j
    double precision :: best_diff, diff

    used = .false.
    do ii = 1, n_in
      best_diff = 1.0d30
      best_j = ii
      do jj = 1, n_in
        if (.not. used(jj)) then
          diff = abs(w_ref_in(ii) - w_target_in(jj))
          if (diff < best_diff) then
            best_diff = diff
            best_j = jj
          end if
        end if
      end do
      w_reord_out(ii) = w_target_in(best_j)
      used(best_j) = .true.
    end do
  end subroutine reorder_by_closest

end program test_dsygvx_bv
