! SSYGVX reverse_vector: strict layout; eigenvalue-only FD uses DSYGVX on DP-promoted (A,B); no STOP.
program test_ssygvx_bv
  use, intrinsic :: iso_fortran_env, only: real64
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: ssygvx, ssygvx_bv, dsygvx
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n, itype = 1
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  character :: jobz, range, uplo
  integer :: info, m, m_orig, i, j, uplo_idx, iseed(4), idir, it, n_checked
  integer :: lwork, lwork_l, lwork_fd, lw_l, infq
  real :: vl, vu, abstol, h, r(1)
  real :: a(lda, n), b(ldb, n), w(n), wd(n), z(ldz, n), zd(ldz, n)
  real :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)
  real :: ad_bv(ndir, lda, n), bd_bv(ndir, ldb, n)
  real :: w_orig(n), w_b(n), z_b(ldz, n)
  real :: a0(lda, n), b0(ldb, n), adir(lda, n), bdir(lda, n)
  real :: adir_full(ndir, lda, n), bdir_full(ndir, ldb, n)
  real :: vjp_ad, vjp_fd, abs_err, abs_ref, rel_err, max_rel_err
  real, parameter :: fail_tol = 1.0e-3
  logical :: fd_ok, suite_all, uplo_pass, bv_ok
  real, allocatable :: work(:)
  real, allocatable :: workd_bv(:, :)
  integer :: iwork(5 * n), ifail(n)
  double precision, allocatable :: work_fd(:)
  double precision :: aq(lda, n), bq(ldb, n), wq(n), zq(ldz, n)
  double precision :: vl8, vu8, abst8

  jobz = 'V'
  range = 'A'
  vl = 0.0
  vu = 0.0
  abstol = 0.0
  h = 1.0e-3
  zd = 0.0

  allocate(work(1))
  lwork = -1
  call ssygvx(itype, jobz, range, 'L', n, a, lda, b, ldb, vl, vu, 0, 0, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  lwork_l = max(1, int(work(1)))
  lwork = -1
  call ssygvx(itype, jobz, range, 'U', n, a, lda, b, ldb, vl, vu, 0, 0, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  lwork = max(lwork_l, max(1, int(work(1))))
  deallocate(work)
  allocate(work(lwork), workd_bv(ndir, lwork))

  vl8 = 0.0d0
  vu8 = 0.0d0
  abst8 = 0.0d0
  aq = 0.0d0
  bq = 0.0d0
  allocate(work_fd(1))
  lwork_fd = -1
  call dsygvx(itype, jobz, range, 'L', n, aq, lda, bq, ldb, vl8, vu8, 0, 0, abst8, m, wq, zq, ldz, work_fd, lwork_fd, iwork, ifail, infq)
  lw_l = max(1, int(work_fd(1)))
  lwork_fd = -1
  call dsygvx(itype, jobz, range, 'U', n, aq, lda, bq, ldb, vl8, vu8, 0, 0, abst8, m, wq, zq, ldz, work_fd, lwork_fd, iwork, ifail, infq)
  lwork_fd = max(lw_l, max(1, int(work_fd(1))))
  deallocate(work_fd)
  allocate(work_fd(lwork_fd))

  suite_all = .true.
  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    uplo_pass = .false.

    iseed = (/144, MOD(3865+(42 + uplo_idx)*7, 4096), MOD(3849+(42 + uplo_idx)*13, 4096), 2*MOD(1714+(42 + uplo_idx)*19, 2048)+1/)

    a0 = 0.0
    b0 = 0.0
    do i = 1, n
      a0(i, i) = real(i)
      b0(i, i) = real(n + 3)
    end do
    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, r)
          a0(i, j) = (r(1) * 2.0 - 1.0) * 0.1
          call slarnv(1, iseed, 1, r)
          b0(i, j) = (r(1) * 2.0 - 1.0) * 0.08
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call slarnv(1, iseed, 1, r)
          a0(i, j) = (r(1) * 2.0 - 1.0) * 0.1
          call slarnv(1, iseed, 1, r)
          b0(i, j) = (r(1) * 2.0 - 1.0) * 0.08
        end do
      end do
    end if

    a = a0
    b = b0
    call ssygvx(itype, jobz, range, uplo, n, a, lda, b, ldb, vl, vu, 0, 0, abstol, m_orig, w_orig, z, ldz, work, lwork, &
        iwork, ifail, info)
    if (info /= 0 .or. m_orig /= n) then
      write (*, *) 'SKIP UPLO=', uplo, ': SSYGVX primal info or m/=n', info, m_orig
    else if (has_tiny_eigengap_real_sp(w_orig, n)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
    end do

    adir_full = 0.0
    bdir_full = 0.0
    do idir = 1, ndir
      if (uplo == 'L') then
        do j = 1, n
          do i = j + 1, n
            call slarnv(1, iseed, 1, r)
            adir_full(idir, i, j) = (r(1) * 2.0 - 1.0) * 0.15
            call slarnv(1, iseed, 1, r)
            bdir_full(idir, i, j) = (r(1) * 2.0 - 1.0) * 0.12
          end do
        end do
        do i = 1, n
          call slarnv(1, iseed, 1, r)
          adir_full(idir, i, i) = (r(1) * 2.0 - 1.0) * 0.15
          call slarnv(1, iseed, 1, r)
          bdir_full(idir, i, i) = (r(1) * 2.0 - 1.0) * 0.05
        end do
      else
        do j = 1, n
          do i = 1, j - 1
            call slarnv(1, iseed, 1, r)
            adir_full(idir, i, j) = (r(1) * 2.0 - 1.0) * 0.15
            call slarnv(1, iseed, 1, r)
            bdir_full(idir, i, j) = (r(1) * 2.0 - 1.0) * 0.12
          end do
        end do
        do i = 1, n
          call slarnv(1, iseed, 1, r)
          adir_full(idir, i, i) = (r(1) * 2.0 - 1.0) * 0.15
          call slarnv(1, iseed, 1, r)
          bdir_full(idir, i, i) = (r(1) * 2.0 - 1.0) * 0.05
        end do
      end if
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
          call slarnv(1, iseed, 1, wd(i))
          wd(i) = wd(i) * 2.0 - 1.0
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do
      a = a0
      b = b0
      work = 0.0
      workd_bv = 0.0
      call ssygvx_bv(itype, jobz, range, uplo, n, a, ad_bv, lda, b, bd_bv, ldb, vl, vu, 0, 0, abstol, m, w_b, wd_mv, z_b, &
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
    write (*, *) 'PASS (SSYGVX reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (SSYGVX reverse_vector)'
  end if

  deallocate(work, workd_bv, work_fd)

contains

  subroutine check_one_direction(idir, ok, rel_out)
    integer, intent(in) :: idir
    logical, intent(out) :: ok
    real, intent(out) :: rel_out

    real(real64), parameter :: hdp = 1.0d-4
    integer :: i2, j2, inf2, mdp
    integer :: iwloc(5 * n), ifloc(n)
    double precision :: a0d(lda, n), b0d(ldb, n), dad(lda, n), dbd(ldb, n)
    double precision :: apd(lda, n), amd(lda, n), bpd(ldb, n), bmd(ldb, n)
    double precision :: wpd(n), wmd(n), wref(n), wpr(n), wmr(n)
    double precision :: zloc(ldz, n)
    double precision :: acc, dvd

    ok = .false.
    rel_out = 0.0

    adir(:, :) = adir_full(idir, :, :)
    bdir(:, :) = bdir_full(idir, :, :)

    vjp_ad = 0.0
    if (uplo == 'L') then
      do j2 = 1, n
        do i2 = j2, n
          vjp_ad = vjp_ad + adir(i2, j2) * ad_bv(idir, i2, j2) + bdir(i2, j2) * bd_bv(idir, i2, j2)
        end do
      end do
    else
      do j2 = 1, n
        do i2 = 1, j2
          vjp_ad = vjp_ad + adir(i2, j2) * ad_bv(idir, i2, j2) + bdir(i2, j2) * bd_bv(idir, i2, j2)
        end do
      end do
    end if

    a0d = 0.0d0
    b0d = 0.0d0
    dad = 0.0d0
    dbd = 0.0d0
    if (uplo == 'L') then
      do j2 = 1, n
        do i2 = j2, n
          a0d(i2, j2) = real(a0(i2, j2), real64)
          b0d(i2, j2) = real(b0(i2, j2), real64)
          dad(i2, j2) = real(adir(i2, j2), real64)
          dbd(i2, j2) = real(bdir(i2, j2), real64)
        end do
      end do
    else
      do j2 = 1, n
        do i2 = 1, j2
          a0d(i2, j2) = real(a0(i2, j2), real64)
          b0d(i2, j2) = real(b0(i2, j2), real64)
          dad(i2, j2) = real(adir(i2, j2), real64)
          dbd(i2, j2) = real(bdir(i2, j2), real64)
        end do
      end do
    end if

    apd = a0d + hdp * dad
    amd = a0d - hdp * dad
    bpd = b0d + hdp * dbd
    bmd = b0d - hdp * dbd
    do i2 = 1, n
      if (bpd(i2, i2) <= 0.1d0) bpd(i2, i2) = 0.1d0
      if (bmd(i2, i2) <= 0.1d0) bmd(i2, i2) = 0.1d0
    end do

    call dsygvx(itype, jobz, range, uplo, n, apd, lda, bpd, ldb, vl8, vu8, 0, 0, abst8, mdp, wpd, zloc, ldz, work_fd, lwork_fd, &
        iwloc, ifloc, inf2)
    if (inf2 /= 0 .or. mdp /= n) return
    call dsygvx(itype, jobz, range, uplo, n, amd, lda, bmd, ldb, vl8, vu8, 0, 0, abst8, mdp, wmd, zloc, ldz, work_fd, lwork_fd, &
        iwloc, ifloc, inf2)
    if (inf2 /= 0 .or. mdp /= n) return

    do i2 = 1, n
      wref(i2) = real(w_orig(i2), real64)
    end do
    call reorder_by_closest64(n, wref, wpd, wpr)
    call reorder_by_closest64(n, wref, wmd, wmr)

    acc = 0.0d0
    do i2 = 1, n
      dvd = (wpr(i2) - wmr(i2)) / (2.0d0 * hdp)
      acc = acc + real(wd(i2), real64) * dvd
    end do
    vjp_fd = real(acc, kind(1.0))

    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) return
    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    rel_out = abs_err / abs_ref
    ok = .true.
  end subroutine check_one_direction

  subroutine reorder_by_closest64(n_in, w_ref_in, w_target_in, w_reord_out)
    integer, intent(in) :: n_in
    real(real64), intent(in) :: w_ref_in(n_in), w_target_in(n_in)
    real(real64), intent(out) :: w_reord_out(n_in)
    logical :: used(n_in)
    integer :: ii, jj, best_j
    real(real64) :: best_diff, diff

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
  end subroutine reorder_by_closest64

end program test_ssygvx_bv
