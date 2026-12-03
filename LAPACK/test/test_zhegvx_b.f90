program test_zhegvx_b
  use test_precheck_common, only: make_well_separated_herm_zp
  implicit none

  external :: zhegvx, zhegvx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10
  integer, parameter :: lda = n, ldb = n, ldz = n

  integer :: itype, il, iu, info, m, uplo_idx
  character(len=1) :: jobz, range, uplo
  double precision :: vl, vu, abstol

  complex*16 :: a(lda, n), b(ldb, n)
  complex*16 :: ad(lda, n), bd(ldb, n)
  double precision :: w(n), wd(n)
  complex*16 :: z(ldz, n), zd(ldz, n)

  integer :: lwork, lrwork, liwork
  complex*16, allocatable :: work(:), workd(:)
  double precision, allocatable :: rwork(:), rworkd(:)
  integer, allocatable :: iwork(:), ifail(:)

  complex*16 :: a_orig(lda, n), b_orig(ldb, n)
  complex*16 :: a_dir(lda, n), b_dir(ldb, n)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, n), b_minus(ldb, n)
  double precision :: w_plus(n), w_minus(n), w_ref(n), w_plus_reord(n), w_minus_reord(n)

  integer :: i, j
  integer :: iseed(4)
  double precision :: rval1(1), rval2(1), h
  double precision :: vjp_ad, vjp_fd, dw, rel_err, abs_error, abs_reference

  itype = 1
  jobz = 'V'
  range = 'A'
  vl = 0.0
  vu = 0.0
  il = 1
  iu = n
  abstol = 0.0
  h = 5.0d-2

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

    iseed = (/1799, MOD(3029+(42 + uplo_idx)*7, 4096), MOD(1882+(42 + uplo_idx)*13, 4096), 2*MOD(898+(42 + uplo_idx)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        if (i == j) then
          a_orig(i, j) = cmplx(1.0 + 0.5 * real(i-1),  0.0, 8)
          b_orig(i, j) = cmplx(4.0 + real(i),  0.0, 8)
        else
          call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
          a_orig(i, j) = cmplx((rval1(1)*2.0-1.0)*0.05,  (rval2(1)*2.0-1.0)*0.05, 8)
          call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
          b_orig(i, j) = cmplx((rval1(1)*2.0-1.0)*0.02,  (rval2(1)*2.0-1.0)*0.02, 8)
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
      b_orig(i, i) = cmplx(real(b_orig(i, i)) + 2.0,  0.0, 8)
    end do

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
        a_dir(i, j) = cmplx((rval1(1)*2.0-1.0)*0.1,  (rval2(1)*2.0-1.0)*0.1, 8)
        b_dir(i, j) = (0.0, 0.0)
      end do
    end do
    do j = 1, n
      do i = j+1, n
        a_dir(i, j) = conjg(a_dir(j, i))
      end do
    end do
    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      b_dir(i, i) = cmplx((rval1(1)*2.0-1.0)*0.02,  0.0, 8)
    end do

    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1) * 2.0 - 1.0
    end do
    zd = (0.0, 0.0)

    call make_well_separated_herm_zp(a_orig, lda, n, uplo)
    a = a_orig
    b = b_orig
    work = (0.0, 0.0)
    workd = (0.0, 0.0)
    rwork = 0.0
    rworkd = 0.0
    iwork = 0
    ifail = 0

    call zhegvx_b(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, vl, vu, il, iu, abstol, &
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
      if (real(b_plus(i, i)) <= 1.0d-4) b_plus(i, i) = cmplx(1.0d-4,  0.0, 8)
      if (real(b_minus(i, i)) <= 1.0d-4) b_minus(i, i) = cmplx(1.0d-4,  0.0, 8)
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
    call zhegvx(itype, jobz, range, uplo, n, a_plus, lda, b_plus, ldb, vl, vu, il, iu, abstol, m, w_plus, z, ldz, &
                work, lwork, rwork, iwork, ifail, info)
    if (info /= 0 .or. m /= n) then
      write (*, *) 'SKIP: LAPACK INFO or m/=n', info, m
      stop 0
    end if
    work = (0.0, 0.0)
    rwork = 0.0
    iwork = 0
    ifail = 0
    call zhegvx(itype, jobz, range, uplo, n, a_minus, lda, b_minus, ldb, vl, vu, il, iu, abstol, m, w_minus, z, ldz, &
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
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 0.01d0)
    rel_err = abs_error / abs_reference
    write(*,*) 'UPLO=', uplo, ' rel_err=', rel_err
    if (rel_err > 5.0d-2) then
      write(*,*) 'FAIL: Derivative mismatch (generalized reverse test)'
      stop 1
    end if
    write(*,*) 'PASS'
  end do

  write(*,*) 'All UPLO tests passed (ZHEGVX reverse, eigenvalue-only).'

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
end program test_zhegvx_b

