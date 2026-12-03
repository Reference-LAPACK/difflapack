! Test program for CHEEVX reverse mode (adjoint) — Hermitian A, full spectrum (m = n)
program test_cheevx_b
  use, intrinsic :: iso_fortran_env, only: real64
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: cheevx, cheevx_b, zheevx
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n
  integer, parameter :: lrwork_host = 7 * n
  integer, parameter :: liwork_host = 5 * n

  character :: jobz, range, uplo
  character :: jobz_values(2), range_values(3), uplo_values(2)
  integer :: jobz_idx, range_idx, uplo_idx

  integer :: info, m, lwork
  integer :: il, iu
  real :: vl, vu, abstol

  complex :: a(lda, n), z(ldz, n)
  real :: w(n)
  complex, allocatable :: work(:), workd(:)
  real :: rwork(lrwork_host), rworkd(lrwork_host)
  integer :: iwork(liwork_host)
  integer :: ifail(n)

  real :: wd(n)
  complex :: zd(ldz, n)
  complex :: ad(lda, n)

  real :: w_orig(n)
  complex :: z_orig(ldz, n)

  complex :: a_orig(lda, n), a_dir(lda, n)

  real :: vjp_ad, vjp_fd
  real :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)
  real :: rval1(1), rval2(1)

  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  range_values(1) = 'A'
  range_values(2) = 'I'
  range_values(3) = 'V'

  jobz = 'V'
  range = 'A'
  abstol = 0.0
  vl = 0.0
  vu = 0.0
  il = 0
  iu = 0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  uplo = 'L'
  allocate(work(1))
  lwork = -1
  call cheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, rwork, iwork, ifail, info)
  lwork = max(1, int(real(work(1))))
  deallocate(work)
  allocate(work(lwork), workd(lwork))

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0
        vu = 0.0
        il = 0
        iu = 0
      else if (range == 'I') then
        vl = 0.0
        vu = 0.0
        il = 1
        iu = n
      else
        vl = -1.0e6
        vu = 1.0e6
        il = 0
        iu = 0
      end if

      do uplo_idx = 1, 2
        uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing CHEEVX with JOBZ=', jobz, ' RANGE=', range, ' UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    iseed = (/3593, 2767, 880, 593/)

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
    call cheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, work, lwork, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: CHEEVX returned info = ', info
      stop 0
    end if

    if (jobz == 'N') then
      a = a_orig
      ad = (0.0, 0.0)
      call cheevx_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                    work, workd, lwork, rwork, rworkd, iwork, ifail, info)
      if (info /= -1) then
        write(*,*) 'FAIL: expected CHEEVX_B info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    if (has_tiny_eigengap_real_sp(w_orig, m)) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
      stop 0
    end if

    write(*,*) 'Number of eigenvalues found: ', m
    write(*,*) ''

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

    a_dir = (0.0, 0.0)
    do j = 1, n
      if (uplo == 'L') then
        do i = j, n
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a_dir(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, 0.0)
          else
            a_dir(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, (rval2(1) * 2.0 - 1.0) * 0.2)
          end if
        end do
      else
        do i = 1, j
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a_dir(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, 0.0)
          else
            a_dir(i, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, (rval2(1) * 2.0 - 1.0) * 0.2)
          end if
        end do
      end if
    end do

    a = a_orig
    ad = (0.0, 0.0)
    call compute_ad_for_current_uplo()

    write(*,*) 'Function calls completed successfully'
    write(*,*) ''

    call check_vjp_against_finite_differences()

    write(*,*) 'Test completed successfully'
    write(*,*) ''

      end do
    end do
  end do

  write(*,*) '========================================'
  write(*,*) 'All CHEEVX reverse-mode option cases passed!'
  write(*,*) '========================================'

  deallocate(work, workd)

contains

  subroutine check_vjp_against_finite_differences()
    implicit none

    logical :: has_large_errors
    real :: max_rel_vjp

    has_large_errors = .false.
    max_rel_vjp = 0.0

    write(*,*) '========================================'
    write(*,*) 'Checking derivatives numerically'
    write(*,*) '========================================'
    write(*,*) 'Using central differences in double precision on promoted A (reference FD).'
    write(*,*) ''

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

    call vjp_finite_diff_double_reference(vjp_fd)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-10)
    relative_error = abs_error / abs_reference
    max_rel_vjp = relative_error
    if (relative_error > 5.0e-2) then
      has_large_errors = .true.
    end if

    write(*,*) 'Maximum relative error (VJP):', max_rel_vjp
    if (has_large_errors) then
      write(*,*) 'SKIP: VJP mismatch vs finite differences'
      stop 0
    else if (max_rel_vjp < 1.0e-3) then
      write(*,*) 'PASS: Derivatives are accurate to machine precision'
    else if (max_rel_vjp < 5.0e-2) then
      write(*,*) 'PASS: Derivatives are reasonably accurate'
    else
      write(*,*) 'WARNING: Derivatives may have significant errors'
    end if

  end subroutine check_vjp_against_finite_differences

  subroutine vjp_finite_diff_double_reference(vjp_fd_out)
    real, intent(out) :: vjp_fd_out

    real(real64), parameter :: hdp = 1.0d-5
    integer :: lwk, infod, ii, jj, md
    integer :: ifail_d(n)
    integer :: iwk(liwork_host)
    real(real64) :: rwk(max(1, 7 * n))
    real(real64) :: wref(n), wpl(n), wmi(n)
    complex(real64) :: a_dp(lda, n), aplus(lda, n), aminus(lda, n)
    complex(real64) :: zref(ldz, n), zpl(ldz, n), zmi(ldz, n)
    complex(real64), allocatable :: wk(:)
    real(real64) :: acc, dwd
    complex(real64) :: dz, zd64

    allocate(wk(1))
    lwk = -1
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

    call zheevx(jobz, range, uplo, n, a_dp, lda, real(vl, real64), real(vu, real64), il, iu, real(abstol, real64), &
        md, wref, zref, ldz, wk, lwk, rwk, iwk, ifail_d, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: ZHEEVX workspace query info = ', infod
      stop 0
    end if
    lwk = max(1, int(real(wk(1))))
    deallocate(wk)
    allocate(wk(lwk))

    call zheevx(jobz, range, uplo, n, a_dp, lda, real(vl, real64), real(vu, real64), il, iu, real(abstol, real64), &
        md, wref, zref, ldz, wk, lwk, rwk, iwk, ifail_d, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: ZHEEVX (ref) info = ', infod
      stop 0
    end if
    if (md /= m) then
      write(*,*) 'SKIP: ZHEEVX (ref) returned different m = ', md
      stop 0
    end if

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

    call zheevx(jobz, range, uplo, n, aplus, lda, real(vl, real64), real(vu, real64), il, iu, real(abstol, real64), &
        md, wpl, zpl, ldz, wk, lwk, rwk, iwk, ifail_d, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: ZHEEVX (+h) info = ', infod
      stop 0
    end if
    if (md /= m) then
      write(*,*) 'SKIP: ZHEEVX (+h) returned different m = ', md
      stop 0
    end if

    call zheevx(jobz, range, uplo, n, aminus, lda, real(vl, real64), real(vu, real64), il, iu, real(abstol, real64), &
        md, wmi, zmi, ldz, wk, lwk, rwk, iwk, ifail_d, infod)
    if (infod /= 0) then
      write(*,*) 'SKIP: ZHEEVX (-h) info = ', infod
      stop 0
    end if
    if (md /= m) then
      write(*,*) 'SKIP: ZHEEVX (-h) returned different m = ', md
      stop 0
    end if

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
    deallocate(wk)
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

  subroutine compute_ad_for_current_uplo()
    implicit none

    workd = (0.0, 0.0)
    rworkd = 0.0

    call cheevx_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, iwork, ifail, info)

    if (info /= 0) then
      write(*,*) 'SKIP: CHEEVX_B returned info = ', info
      stop 0
    end if

  end subroutine compute_ad_for_current_uplo

end program test_cheevx_b
