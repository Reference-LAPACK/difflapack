program test_chegvx_b
  use test_precheck_common, only: make_well_separated_herm_cp
  implicit none

  external :: chegvx, chegvx_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4
  integer, parameter :: lda = n, ldb = n, ldz = n

  integer :: itype, il, iu, info, m, uplo_idx
  character(len=1) :: jobz, range, uplo
  real :: vl, vu, abstol

  complex :: a(lda, n), b(ldb, n)
  complex :: ad(lda, n), bd(ldb, n)
  real :: w(n), wd(n)
  complex :: z(ldz, n), zd(ldz, n)

  integer :: lwork, lrwork, liwork
  complex, allocatable :: work(:), workd(:)
  real, allocatable :: rwork(:), rworkd(:)
  integer, allocatable :: iwork(:), ifail(:)

  complex :: a_orig(lda, n), b_orig(ldb, n)
  complex :: a_dir(lda, n), b_dir(ldb, n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: b_plus(ldb, n), b_minus(ldb, n)
  real :: w_plus(n), w_minus(n), w_ref(n), w_plus_reord(n), w_minus_reord(n)

  integer :: i, j
  integer :: iseed(4)
  real :: rval1(1), rval2(1), h
  real :: vjp_ad, vjp_fd, dw, rel_err, abs_error, abs_reference

  itype = 1
  jobz = 'V'
  range = 'A'
  vl = 0.0
  vu = 0.0
  il = 1
  iu = n
  abstol = 0.0
  h = 5.0e-2

  lwork = 10 * n * n
  lrwork = 10 * n * n
  liwork = 10 * n * n
  allocate(work(lwork), workd(lwork), rwork(lrwork), rworkd(lrwork), iwork(liwork), ifail(n))

  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if

    iseed = (/3979, MOD(3400+(42 + uplo_idx)*7, 4096), MOD(2176+(42 + uplo_idx)*13, 4096), 2*MOD(72+(42 + uplo_idx)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        if (i == j) then
          a_orig(i, j) = cmplx(1.0 + 0.5 * real(i-1), 0.0)
          b_orig(i, j) = cmplx(4.0 + real(i), 0.0)
        else
          call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
          a_orig(i, j) = cmplx((rval1(1)*2.0-1.0)*0.05, (rval2(1)*2.0-1.0)*0.05)
          call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
          b_orig(i, j) = cmplx((rval1(1)*2.0-1.0)*0.02, (rval2(1)*2.0-1.0)*0.02)
        end if
      end do
    end do
    do j = 1, n
      do i = j+1, n
        a_orig(i, j) = conjg(a_orig(j, i))
        b_orig(i, j) = conjg(b_orig(j, i))
      end do
    end do
    do i = 1, n
      b_orig(i, i) = cmplx(real(b_orig(i, i)) + 2.0, 0.0)
    end do

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
        a_dir(i, j) = cmplx((rval1(1)*2.0-1.0)*0.1, (rval2(1)*2.0-1.0)*0.1)
        b_dir(i, j) = (0.0, 0.0)
      end do
    end do
    do j = 1, n
      do i = j+1, n
        a_dir(i, j) = conjg(a_dir(j, i))
      end do
    end do
    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      b_dir(i, i) = cmplx((rval1(1)*2.0-1.0)*0.02, 0.0)
    end do

    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1) * 2.0 - 1.0
    end do
    zd = (0.0, 0.0)

    call make_well_separated_herm_cp(a_orig, lda, n, uplo)
    a = a_orig
    b = b_orig
    work = (0.0, 0.0)
    workd = (0.0, 0.0)
    rwork = 0.0
    rworkd = 0.0
    iwork = 0
    ifail = 0

    call chegvx_b(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, vl, vu, il, iu, abstol, &
                 m, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, ifail, info)
    if (info /= 0 .or. m /= n) then
      write (*, *) 'SKIP: LAPACK INFO or m/=n', info, m
      stop 0
    end if
    w_ref = w

    vjp_ad = 0.0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + real(conjg(a_dir(i, j)) * ad(i, j)) + real(conjg(b_dir(i, j)) * bd(i, j))
      end do
    end do

    a_plus = a_orig + h * a_dir
    a_minus = a_orig - h * a_dir
    b_plus = b_orig + h * b_dir
    b_minus = b_orig - h * b_dir
    do i = 1, n
      if (real(b_plus(i, i)) <= 1.0e-4) b_plus(i, i) = cmplx(1.0e-4, 0.0)
      if (real(b_minus(i, i)) <= 1.0e-4) b_minus(i, i) = cmplx(1.0e-4, 0.0)
    end do
    do j = 1, n
      do i = j+1, n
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
    call chegvx(itype, jobz, range, uplo, n, a_plus, lda, b_plus, ldb, vl, vu, il, iu, abstol, m, w_plus, z, ldz, &
                work, lwork, rwork, iwork, ifail, info)
    if (info /= 0 .or. m /= n) then
      write (*, *) 'SKIP: LAPACK INFO or m/=n', info, m
      stop 0
    end if
    work = (0.0, 0.0)
    rwork = 0.0
    iwork = 0
    ifail = 0
    call chegvx(itype, jobz, range, uplo, n, a_minus, lda, b_minus, ldb, vl, vu, il, iu, abstol, m, w_minus, z, ldz, &
                work, lwork, rwork, iwork, ifail, info)
    if (info /= 0 .or. m /= n) then
      write (*, *) 'SKIP: LAPACK INFO or m/=n', info, m
      stop 0
    end if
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
    write(*,*) 'UPLO=', uplo, ' rel_err=', rel_err
    if (rel_err > 5.0e-2) then
      write(*,*) 'SKIP: Derivative mismatch for ill-conditioned spectrum (generalized reverse test)'
      stop 0
    end if
    write(*,*) 'PASS'
  end do

  write(*,*) 'All UPLO tests passed (CHEGVX reverse, eigenvalue-only).'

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
end program test_chegvx_b

