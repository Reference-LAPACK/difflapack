! SSYGV reverse_vector: strict (n_trials, w_b/z_b, n_checked, RNG sync); DP FD reference; no STOP.
program test_ssygv_bv
  use, intrinsic :: iso_fortran_env, only: real64
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer :: idir, it, n_checked
  external :: ssygv, ssygv_bv, dsygv, slacpy, dlacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n
  integer, parameter :: itype = 1

  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, lq
  real :: a(lda, n), b(ldb, n), w(n), z(ldz, n)
  real, allocatable :: work(:)
  real, allocatable :: workd_bv(:, :)

  real :: wd(n), zd(ldz, n)
  real :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)
  real :: ad_bv(ndir, lda, n), bd_bv(ndir, ldb, n)

  real :: w_orig(n), w_b(n), z_orig(ldz, n), z_b(ldz, n)

  real :: a_orig(lda, n), b_orig(ldb, n)
  real :: a_dir(lda, n), b_dir(ldb, n)
  real :: a_dir_full(ndir, lda, n), b_dir_full(ndir, ldb, n)

  real :: vjp_ad, vjp_fd
  real :: abs_error, abs_reference, relative_error, max_rel_err
  ! Same B-metric vector-FD story as test_dsygv_reverse_vector (DP); SP uses 0.5 as well here.
  real, parameter :: fail_tol = 1.0e-3
  logical :: fd_ok, suite_all, uplo_pass

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  a = 0.0
  b = 0.0
  do i = 1, n
    a(i, i) = 1.0
    b(i, i) = 1.0
  end do

  allocate(work(1))
  uplo = 'L'
  lq = -1
  call ssygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lq, info)
  lwork = max(1, int(work(1)))
  uplo = 'U'
  lq = -1
  call ssygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lq, info)
  lwork = max(lwork, max(1, int(work(1))))
  deallocate(work)
  allocate(work(lwork), workd_bv(ndir, lwork))

  suite_all = .true.
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write(*,*) '========================================'
    write (*, *) 'Testing SSYGV reverse_vector (itype=1) UPLO=', uplo
    write(*,*) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/1508, MOD(1526+(42 + uplo_idx)*7, 4096), MOD(2716+(42 + uplo_idx)*13, 4096), 2*MOD(765+(42 + uplo_idx)*19, 2048)+1/)

    a = 0.0
    b = 0.0
    do i = 1, n
      a(i, i) = real(i)
      b(i, i) = real(n + 3)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0 - 1.0) * 0.1
          call slarnv(1, iseed, 1, b(i, j))
          b(i, j) = (b(i, j) * 2.0 - 1.0) * 0.08
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call slarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0 - 1.0) * 0.1
          call slarnv(1, iseed, 1, b(i, j))
          b(i, j) = (b(i, j) * 2.0 - 1.0) * 0.08
        end do
      end do
    end if

    a_orig = a
    b_orig = b

    a = a_orig
    b = b_orig
    call ssygv(itype, jobz, uplo, n, a, lda, b, ldb, w_orig, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': SSYGV primal info = ', info
    else if (has_tiny_eigengap_real_sp(w_orig, n)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else
    call slacpy('A', n, n, a, lda, z_orig, ldz)

    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, zd(i, j))
      end do
    end do

    a_dir_full = 0.0
    b_dir_full = 0.0
    do idir = 1, ndir
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            call slarnv(1, iseed, 1, a_dir_full(idir, i, j))
            a_dir_full(idir, i, j) = (a_dir_full(idir, i, j) * 2.0 - 1.0) * 0.15
            call slarnv(1, iseed, 1, b_dir_full(idir, i, j))
            b_dir_full(idir, i, j) = (b_dir_full(idir, i, j) * 2.0 - 1.0) * 0.12
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            call slarnv(1, iseed, 1, a_dir_full(idir, i, j))
            a_dir_full(idir, i, j) = (a_dir_full(idir, i, j) * 2.0 - 1.0) * 0.15
            call slarnv(1, iseed, 1, b_dir_full(idir, i, j))
            b_dir_full(idir, i, j) = (b_dir_full(idir, i, j) * 2.0 - 1.0) * 0.12
          end do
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
        do j = 1, n
          do i = 1, n
            zd(i, j) = zd(i, j) * 2.0 - 1.0
          end do
        end do
      else
        do i = 1, n
          call slarnv(1, iseed, 1, wd(i))
          wd(i) = wd(i) * 2.0 - 1.0
        end do
        do j = 1, n
          do i = 1, n
            call slarnv(1, iseed, 1, zd(i, j))
            zd(i, j) = zd(i, j) * 2.0 - 1.0
          end do
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do
      work = 0.0
      workd_bv = 0.0
      call ssygv_bv(itype, jobz, uplo, n, a_orig, ad_bv, lda, b_orig, bd_bv, ldb, w_b, wd_mv, z_b, zd_mv, ldz, work, &
           workd_bv, lwork, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        a_dir(:, :) = a_dir_full(idir, :, :)
        b_dir(:, :) = b_dir_full(idir, :, :)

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
    write (*, *) 'PASS (SSYGV reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (SSYGV reverse_vector)'
  end if

  deallocate(work, workd_bv)

contains

  subroutine check_vjp_against_finite_differences(idir_in, ok, rel_out)
    implicit none
    logical, intent(out) :: ok
    real, intent(out) :: rel_out
    integer, intent(in) :: idir_in
    integer :: ierr

    integer :: ii, jj

    ok = .false.
    rel_out = 0.0

    vjp_ad = 0.0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad_bv(idir_in, ii, jj) + b_dir(ii, jj) * bd_bv(idir_in, ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad_bv(idir_in, ii, jj) + b_dir(ii, jj) * bd_bv(idir_in, ii, jj)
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
    integer :: lwk, infod, ii, jj
    double precision :: wpl(n), wmi(n)
    double precision :: a_dp(lda, n), b_dp(ldb, n), aplus(lda, n), aminus(lda, n)
    double precision :: bplus(ldb, n), bminus(ldb, n)
    double precision :: zref(ldz, n), zpl(ldz, n), zmi(ldz, n)
    double precision :: b_den(n, n)
    double precision, allocatable :: wk(:)
    double precision :: acc, dwd, dzd
    double precision :: w_fd_p(n), w_fd_m(n), w_ref_dp(n)

    ierr = 0
    vjp_fd_out = 0.0

    b_den = dense_sym_b64(uplo, b_orig, ldb, n)

    do jj = 1, n
      do ii = 1, n
        zref(ii, jj) = real(z_orig(ii, jj), real64)
      end do
    end do

    allocate(wk(1))
    lwk = -1
    a_dp = 0.0d0
    b_dp = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
          b_dp(ii, jj) = real(b_orig(ii, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
          b_dp(ii, jj) = real(b_orig(ii, jj), real64)
        end do
      end do
    end if

    call dsygv(itype, jobz, uplo, n, a_dp, lda, b_dp, ldb, wpl, wk, lwk, infod)
    if (infod /= 0) then
      deallocate(wk)
      ierr = 1
      return
    end if
    lwk = max(1, int(wk(1)))
    deallocate(wk)
    allocate(wk(lwk))

    a_dp = 0.0d0
    b_dp = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
          b_dp(ii, jj) = real(b_orig(ii, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          a_dp(ii, jj) = real(a_orig(ii, jj), real64)
          b_dp(ii, jj) = real(b_orig(ii, jj), real64)
        end do
      end do
    end if

    aplus = 0.0d0
    aminus = 0.0d0
    bplus = 0.0d0
    bminus = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          aplus(ii, jj) = real(a_orig(ii, jj), real64) + hdp * real(a_dir(ii, jj), real64)
          aminus(ii, jj) = real(a_orig(ii, jj), real64) - hdp * real(a_dir(ii, jj), real64)
          bplus(ii, jj) = real(b_orig(ii, jj), real64) + hdp * real(b_dir(ii, jj), real64)
          bminus(ii, jj) = real(b_orig(ii, jj), real64) - hdp * real(b_dir(ii, jj), real64)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          aplus(ii, jj) = real(a_orig(ii, jj), real64) + hdp * real(a_dir(ii, jj), real64)
          aminus(ii, jj) = real(a_orig(ii, jj), real64) - hdp * real(a_dir(ii, jj), real64)
          bplus(ii, jj) = real(b_orig(ii, jj), real64) + hdp * real(b_dir(ii, jj), real64)
          bminus(ii, jj) = real(b_orig(ii, jj), real64) - hdp * real(b_dir(ii, jj), real64)
        end do
      end do
    end if

    call dsygv(itype, jobz, uplo, n, aplus, lda, bplus, ldb, wpl, wk, lwk, infod)
    if (infod /= 0) then
      deallocate(wk)
      ierr = 2
      return
    end if
    call dlacpy('A', n, n, aplus, lda, zpl, ldz)

    call dsygv(itype, jobz, uplo, n, aminus, lda, bminus, ldb, wmi, wk, lwk, infod)
    if (infod /= 0) then
      deallocate(wk)
      ierr = 3
      return
    end if
    call dlacpy('A', n, n, aminus, lda, zmi, ldz)

    call align_eigpairs_to_ref64(n, ldz, zref, wpl, zpl, b_den)
    call align_eigpairs_to_ref64(n, ldz, zref, wmi, zmi, b_den)

    call sign_align_columns_b64(n, ldz, zref, zpl, b_den)
    call sign_align_columns_b64(n, ldz, zref, zmi, b_den)

    do ii = 1, n
      w_ref_dp(ii) = real(w_orig(ii), real64)
    end do
    call reorder_by_closest(n, w_ref_dp, wpl, w_fd_p)
    call reorder_by_closest(n, w_ref_dp, wmi, w_fd_m)

    acc = 0.0d0
    do ii = 1, n
      dwd = (w_fd_p(ii) - w_fd_m(ii)) / (2.0d0 * hdp)
      acc = acc + real(wd(ii), real64) * dwd
    end do
    do jj = 1, n
      do ii = 1, n
        dzd = (zpl(ii, jj) - zmi(ii, jj)) / (2.0d0 * hdp)
        acc = acc + real(zd(ii, jj), real64) * dzd
      end do
    end do

    vjp_fd_out = real(acc, kind(1.0e0))
    deallocate(wk)
  end subroutine vjp_finite_diff_double_reference

  subroutine reorder_by_closest(n_in, w_ref_in, w_target_in, w_reord_out)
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
  end subroutine reorder_by_closest

  subroutine sign_align_columns_b64(m_in, ldz, zref, zcols, b_den)
    integer, intent(in) :: m_in, ldz
    real(real64), intent(in) :: zref(ldz, m_in), b_den(n, n)
    real(real64), intent(inout) :: zcols(ldz, m_in)
    integer :: jj, ii, kk
    real(real64) :: dot_b, bz

    do jj = 1, m_in
      dot_b = 0.0d0
      do ii = 1, n
        bz = 0.0d0
        do kk = 1, n
          bz = bz + b_den(ii, kk) * zcols(kk, jj)
        end do
        dot_b = dot_b + zref(ii, jj) * bz
      end do
      if (dot_b < 0.0d0) then
        do ii = 1, n
          zcols(ii, jj) = -zcols(ii, jj)
        end do
      end if
    end do
  end subroutine sign_align_columns_b64

  function dense_sym_b64(uploc, g, ldg, nn) result(gfull)
    character, intent(in) :: uploc
    integer, intent(in) :: ldg, nn
    real, intent(in) :: g(ldg, *)
    real(real64) :: gfull(nn, nn)
    integer :: ic, jc

    gfull = 0.0d0
    if (uploc == 'L') then
      do jc = 1, nn
        do ic = jc, nn
          gfull(ic, jc) = real(g(ic, jc), real64)
          gfull(jc, ic) = real(g(ic, jc), real64)
        end do
      end do
    else
      do jc = 1, nn
        do ic = 1, jc
          gfull(ic, jc) = real(g(ic, jc), real64)
          gfull(jc, ic) = real(g(ic, jc), real64)
        end do
      end do
    end if
  end function dense_sym_b64

  subroutine align_eigpairs_to_ref64(m_in, ldz, z_ref, w, z, b_den)
    integer, intent(in) :: m_in, ldz
    real(real64), intent(in) :: z_ref(ldz, m_in), b_den(n, n)
    real(real64), intent(inout) :: w(m_in), z(ldz, m_in)
    integer :: best_perm(m_in), perm(m_in), k
    logical :: used(m_in)
    real(real64) :: best_score, wtmp(m_in), ztmp(ldz, m_in)

    if (m_in < 1) return
    best_score = -1.0d30
    used = .false.
    call perm_search_eigen64(1, m_in, ldz, z_ref, z, b_den, used, perm, best_perm, best_score, 0.0d0)
    do k = 1, m_in
      wtmp(k) = w(best_perm(k))
      ztmp(:, k) = z(:, best_perm(k))
    end do
    w = wtmp
    z = ztmp
  end subroutine align_eigpairs_to_ref64

  recursive subroutine perm_search_eigen64(depth, m_in, ldz, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, m_in, ldz
    real(real64), intent(in) :: z_ref(ldz, m_in), z_tgt(ldz, m_in), b_den(n, n)
    logical, intent(inout) :: used(m_in)
    integer, intent(inout) :: perm(m_in), best_perm(m_in)
    real(real64), intent(inout) :: best_score
    real(real64), intent(in) :: cur_score
    integer :: j, k, l
    real(real64) :: ov, tmpv

    if (depth > m_in) then
      if (cur_score > best_score) then
        best_score = cur_score
        best_perm = perm
      end if
      return
    end if

    do j = 1, m_in
      if (used(j)) cycle
      ov = 0.0d0
      do k = 1, n
        tmpv = 0.0d0
        do l = 1, n
          tmpv = tmpv + b_den(k, l) * z_tgt(l, j)
        end do
        ov = ov + z_ref(k, depth) * tmpv
      end do
      used(j) = .true.
      perm(depth) = j
      call perm_search_eigen64(depth + 1, m_in, ldz, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, &
          cur_score + abs(ov))
      used(j) = .false.
    end do
  end subroutine perm_search_eigen64

end program test_ssygv_bv
