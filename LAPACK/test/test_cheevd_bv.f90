! CHEEVD reverse_vector: strict coverage (multi-trial wd/zd; ndir tangents; scratch w_b/z_b; n_checked); no STOP.
program test_cheevd_bv
  use, intrinsic :: iso_fortran_env, only: real64
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer :: idir, it, n_checked
  external :: cheevd, cheevd_bv, clacpy, zheevd, zlacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n

  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, liwork, m
  complex :: a(lda, n)
  real :: w(n)
  complex, allocatable :: work(:)
  complex, allocatable :: workd_bv(:, :)
  integer :: lrwork
  real, allocatable :: rwork(:), rworkd_bv(:, :)
  integer, allocatable :: iwork(:)

  real :: wd(n)
  complex :: zd(ldz, n)
  complex :: ad(lda, n)
  complex :: ad_bv(ndir, lda, n)
  real :: wd_mv(ndir, n)
  complex :: zd_mv(ndir, ldz, n)

  real :: w_orig(n)
  complex :: z_orig(ldz, n)

  complex :: a_orig(lda, n), a_dir(lda, n), a_dir_full(ndir, lda, n)

  real :: vjp_ad, vjp_fd
  real :: abs_error, abs_reference, relative_error, max_rel_err
  real, parameter :: fail_tol = 5.0e-2
  logical :: fd_ok, suite_all, uplo_pass, ad_ok

  integer :: i, j
  integer :: iseed(4)
  real :: rval1(1), rval2(1)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  uplo = 'L'
  allocate(work(1), rwork(1), iwork(1))
  lwork = -1
  lrwork = -1
  liwork = -1
  call cheevd(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info)
  lwork = max(1, int(real(work(1))))
  lrwork = max(1, int(rwork(1)))
  liwork = max(1, iwork(1))
  deallocate(work, rwork, iwork)
  allocate(work(lwork), workd_bv(ndir, lwork))
  allocate(rwork(lrwork), rworkd_bv(ndir, lrwork))
  allocate(iwork(liwork))

  m = n

  suite_all = .true.
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write(*,*) '========================================'
    write (*, *) 'Testing CHEEVD reverse_vector UPLO=', uplo
    write(*,*) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/2754, MOD(1384+(42 + uplo_idx)*7, 4096), MOD(3710+(42 + uplo_idx)*13, 4096), 2*MOD(744+(42 + uplo_idx)*19, 2048)+1/)

    a = (0.0, 0.0)
    do i = 1, n
      a(i, i) = cmplx(real(i), 0.0)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          a(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, (rval2(1) * 2.0 - 1.0) * 0.1)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          a(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, (rval2(1) * 2.0 - 1.0) * 0.1)
        end do
      end do
    end if

    a_orig = a

    a = a_orig
    call cheevd(jobz, uplo, n, a, lda, w_orig, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': CHEEVD primal info = ', info
    else if (has_tiny_eigengap_real_sp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    call clacpy('A', n, n, a, lda, z_orig, ldz)

    write (*, *) 'Number of eigenvalues found: ', n
    write (*, *) ''

    ! Legacy drew wd and full zd before building directions; same RNG draws, now stored for trial 1.
    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval1)
        call slarnv(1, iseed, 1, rval2)
        zd(i, j) = cmplx(rval1(1), rval2(1))
      end do
    end do

    a_dir_full = (0.0, 0.0)
    do idir = 1, ndir
      do j = 1, n
        if (uplo == 'L') then
          do i = j, n
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            if (i == j) then
              a_dir_full(idir, i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, 0.0)
            else
              a_dir_full(idir, i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, (rval2(1) * 2.0 - 1.0) * 0.2)
            end if
          end do
        else
          do i = 1, j
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            if (i == j) then
              a_dir_full(idir, i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, 0.0)
            else
              a_dir_full(idir, i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, (rval2(1) * 2.0 - 1.0) * 0.2)
            end if
          end do
        end if
      end do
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
            zd(i, j) = cmplx(2.0 * real(zd(i, j)) - 1.0, 2.0 * aimag(zd(i, j)) - 1.0)
          end do
        end do
      else
        do i = 1, n
          call slarnv(1, iseed, 1, wd(i))
          wd(i) = wd(i) * 2.0 - 1.0
        end do
        do j = 1, n
          do i = 1, n
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            zd(i, j) = cmplx(rval1(1) * 2.0 - 1.0, rval2(1) * 2.0 - 1.0)
          end do
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      a = a_orig
      work = (0.0, 0.0)
      workd_bv = (0.0, 0.0)
      rwork = 0.0
      rworkd_bv = 0.0
      iwork = 0
      call cheevd_bv(jobz, uplo, n, a, ad_bv, lda, w, wd_mv, z_orig, zd_mv, ldz, work, workd_bv, &
           lwork, rwork, rworkd_bv, lrwork, iwork, liwork, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        a_dir(:, :) = a_dir_full(idir, :, :)
        ad(:, :) = ad_bv(idir, :, :)

        call check_vjp_against_finite_differences(fd_ok, relative_error)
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
    write (*, *) 'PASS (CHEEVD reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (CHEEVD reverse_vector)'
  end if

  deallocate(work, workd_bv, rwork, rworkd_bv, iwork)

contains

  subroutine check_vjp_against_finite_differences(ok, rel_out)
    implicit none
    logical, intent(out) :: ok
    real, intent(out) :: rel_out
    integer :: ierr

    ok = .false.
    rel_out = 0.0

    vjp_ad = 0.0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          vjp_ad = vjp_ad + real(conjg(a_dir(i, j)) * ad(i, j))
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          vjp_ad = vjp_ad + real(conjg(a_dir(i, j)) * ad(i, j))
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
    integer :: lwk, lrwk, liwk, infod, ii, jj
    real(real64) :: wref(n), wpl(n), wmi(n)
    complex(real64) :: a_dp(lda, n), aplus(lda, n), aminus(lda, n)
    complex(real64) :: zref(ldz, n), zpl(ldz, n), zmi(ldz, n)
    complex(real64), allocatable :: wk(:)
    real(real64), allocatable :: rwk(:)
    integer, allocatable :: iwk(:)
    real(real64) :: acc, dwd
    complex(real64) :: dz, zd64

    ierr = 0
    vjp_fd_out = 0.0
    allocate(wk(1), rwk(1), iwk(1))
    lwk = -1
    lrwk = -1
    liwk = -1
    a_dp = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          a_dp(i, j) = cmplx(real(real(a_orig(i, j)), real64), real(aimag(a_orig(i, j)), real64), kind=real64)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          a_dp(i, j) = cmplx(real(real(a_orig(i, j)), real64), real(aimag(a_orig(i, j)), real64), kind=real64)
        end do
      end do
    end if

    call zheevd(jobz, uplo, n, a_dp, lda, wref, wk, lwk, rwk, lrwk, iwk, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, rwk, iwk)
      ierr = 1
      return
    end if
    lwk = max(1, int(real(wk(1))))
    lrwk = max(1, int(rwk(1)))
    liwk = max(1, iwk(1))
    deallocate(wk, rwk, iwk)
    allocate(wk(lwk), rwk(lrwk), iwk(liwk))

    call zheevd(jobz, uplo, n, a_dp, lda, wref, wk, lwk, rwk, lrwk, iwk, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, rwk, iwk)
      ierr = 2
      return
    end if
    call zlacpy('A', n, n, a_dp, lda, zref, ldz)

    aplus = (0.0d0, 0.0d0)
    aminus = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          aplus(i, j) = cmplx(real(real(a_orig(i, j)), real64), real(aimag(a_orig(i, j)), real64), kind=real64) &
              + hdp * cmplx(real(real(a_dir(i, j)), real64), real(aimag(a_dir(i, j)), real64), kind=real64)
          aminus(i, j) = cmplx(real(real(a_orig(i, j)), real64), real(aimag(a_orig(i, j)), real64), kind=real64) &
              - hdp * cmplx(real(real(a_dir(i, j)), real64), real(aimag(a_dir(i, j)), real64), kind=real64)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          aplus(i, j) = cmplx(real(real(a_orig(i, j)), real64), real(aimag(a_orig(i, j)), real64), kind=real64) &
              + hdp * cmplx(real(real(a_dir(i, j)), real64), real(aimag(a_dir(i, j)), real64), kind=real64)
          aminus(i, j) = cmplx(real(real(a_orig(i, j)), real64), real(aimag(a_orig(i, j)), real64), kind=real64) &
              - hdp * cmplx(real(real(a_dir(i, j)), real64), real(aimag(a_dir(i, j)), real64), kind=real64)
        end do
      end do
    end if

    call zheevd(jobz, uplo, n, aplus, lda, wpl, wk, lwk, rwk, lrwk, iwk, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, rwk, iwk)
      ierr = 3
      return
    end if
    call zlacpy('A', n, n, aplus, lda, zpl, ldz)

    call zheevd(jobz, uplo, n, aminus, lda, wmi, wk, lwk, rwk, lrwk, iwk, liwk, infod)
    if (infod /= 0) then
      deallocate(wk, rwk, iwk)
      ierr = 4
      return
    end if
    call zlacpy('A', n, n, aminus, lda, zmi, ldz)

    call align_eigpairs_herm64(m, ldz, zref, wpl, zpl)
    call align_eigpairs_herm64(m, ldz, zref, wmi, zmi)
    call phase_align_columns_herm64(m, ldz, zref, zpl)
    call phase_align_columns_herm64(m, ldz, zref, zmi)

    acc = 0.0d0
    do ii = 1, m
      dwd = (wpl(ii) - wmi(ii)) / (2.0d0 * hdp)
      acc = acc + real(wd(ii), real64) * dwd
    end do
    do jj = 1, m
      do ii = 1, n
        dz = (zpl(ii, jj) - zmi(ii, jj)) / (2.0d0 * hdp)
        zd64 = cmplx(real(real(zd(ii, jj)), real64), real(aimag(zd(ii, jj)), real64), kind=real64)
        acc = acc + real(conjg(zd64) * dz, real64)
      end do
    end do

    vjp_fd_out = real(acc, kind(1.0e0))
    deallocate(wk, rwk, iwk)
  end subroutine vjp_finite_diff_double_reference

  subroutine phase_align_columns_herm64(m_in, ldz, zref, z)
    integer, intent(in) :: m_in, ldz
    complex(real64), intent(in) :: zref(ldz, m_in)
    complex(real64), intent(inout) :: z(ldz, m_in)
    integer :: ii, jj
    complex(real64) :: al, ph

    do jj = 1, m_in
      al = (0.0d0, 0.0d0)
      do ii = 1, n
        al = al + conjg(zref(ii, jj)) * z(ii, jj)
      end do
      if (abs(al) > 0.0d0) then
        ph = conjg(al) / abs(al)
        do ii = 1, n
          z(ii, jj) = z(ii, jj) * ph
        end do
      end if
    end do
  end subroutine phase_align_columns_herm64

  subroutine align_eigpairs_herm64(m_in, ldz, z_ref, w, z)
    integer, intent(in) :: m_in, ldz
    complex(real64), intent(in) :: z_ref(ldz, m_in)
    real(real64), intent(inout) :: w(m_in)
    complex(real64), intent(inout) :: z(ldz, m_in)
    integer :: best_perm(m_in), perm(m_in), k
    logical :: used(m_in)
    real(real64) :: best_score, wtmp(m_in)
    complex(real64) :: ztmp(ldz, m_in)

    if (m_in < 1) return
    best_score = -1.0d30
    used = .false.
    call perm_search_herm64(1, m_in, ldz, z_ref, z, used, perm, best_perm, best_score, 0.0d0)
    do k = 1, m_in
      wtmp(k) = w(best_perm(k))
      ztmp(:, k) = z(:, best_perm(k))
    end do
    w = wtmp
    z = ztmp
  end subroutine align_eigpairs_herm64

  recursive subroutine perm_search_herm64(depth, m_in, ldz, z_ref, z_tgt, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, m_in, ldz
    complex(real64), intent(in) :: z_ref(ldz, m_in), z_tgt(ldz, m_in)
    logical, intent(inout) :: used(m_in)
    integer, intent(inout) :: perm(m_in), best_perm(m_in)
    real(real64), intent(inout) :: best_score
    real(real64), intent(in) :: cur_score
    integer :: j, ii
    complex(real64) :: ov
    real(real64) :: sco

    if (depth > m_in) then
      if (cur_score > best_score) then
        best_score = cur_score
        best_perm = perm
      end if
      return
    end if

    do j = 1, m_in
      if (used(j)) cycle
      ov = (0.0d0, 0.0d0)
      do ii = 1, n
        ov = ov + conjg(z_ref(ii, depth)) * z_tgt(ii, j)
      end do
      sco = abs(ov)
      used(j) = .true.
      perm(depth) = j
      call perm_search_herm64(depth + 1, m_in, ldz, z_ref, z_tgt, used, perm, best_perm, best_score, &
          cur_score + sco)
      used(j) = .false.
    end do
  end subroutine perm_search_herm64

end program test_cheevd_bv
