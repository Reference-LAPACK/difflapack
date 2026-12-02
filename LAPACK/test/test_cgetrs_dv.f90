! Vector forward: CGETRS_DV vs FD (TRANS N/T/C).
program test_cgetrs_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cgesv
  implicit none
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 2
  real, parameter :: h = 1.0e-4
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, idir, itrans
  character(len=1) :: trans
  logical :: strict_ok
  integer :: ipiv(n), iseed(4)
  real :: rr(1), ri(1), max_err, rel_err
  complex :: central_diff
  complex :: a(lda,n), b(ldb,nrhs), ad(ndir, lda, n), bd(ndir, ldb, nrhs)
  complex :: a_orig(lda,n), b_orig(ldb,nrhs), ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  complex :: a_plus(lda,n), a_minus(lda,n), b_plus(ldb,nrhs), b_minus(ldb,nrhs)
  external :: cgetrf, cgetrs, cgetrs_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2216, MOD(1582+(42 + strict_try - 1)*7, 4096), MOD(1126+(42 + strict_try - 1)*13, 4096), 2*MOD(1866+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        a_orig(i,j) = cmplx((rr(1)*2-1)*0.3, (ri(1)*2-1)*0.3, 4)
      end do
      a_orig(j,j) = a_orig(j,j) + cmplx(real(n), 0.0e0, 4)
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_orig(i,j) = cmplx(rr(1)*2-1, ri(1)*2-1, 4)
      end do
    end do
    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          ad_orig(idir, i, j) = cmplx(rr(1)*2-1, ri(1)*2-1, 4)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          bd_orig(idir, i, j) = cmplx(rr(1)*2-1, ri(1)*2-1, 4)
        end do
      end do
    end do
    strict_ok = lapack_strict_check_cgesv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1
  a = a_orig
  call cgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) stop 1
  max_err = 0.0e0
  do itrans = 1, 3
    if (itrans == 1) then; trans = 'N'
    else if (itrans == 2) then; trans = 'T'
    else; trans = 'C'; end if
    b = b_orig
    call cgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info /= 0) stop 1
    ad = ad_orig
    bd = bd_orig
    call cgetrs_dv(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
    if (info /= 0) stop 1
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          a_plus = a_orig + h * ad_orig(idir, :, :)
          b_plus = b_orig + h * bd_orig(idir, :, :)
          call cgetrf(n, n, a_plus, lda, ipiv, info_fd)
          if (info_fd /= 0) stop 0
          call cgetrs(trans, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, info_fd)
          if (info_fd /= 0) stop 0
          a_minus = a_orig - h * ad_orig(idir, :, :)
          b_minus = b_orig - h * bd_orig(idir, :, :)
          call cgetrf(n, n, a_minus, lda, ipiv, info_fd)
          if (info_fd /= 0) stop 0
          call cgetrs(trans, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, info_fd)
          if (info_fd /= 0) stop 0
          central_diff = (b_plus(i,j) - b_minus(i,j)) / (2.0e0 * h)
          if (abs(bd(idir, i, j)) > 1.0e-6) then
            rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 2.0e-1) stop 1
        end do
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_cgetrs_dv
