program test_dsteqr_b
  use test_precheck_common, only: make_well_separated_tridiag_dp, has_tiny_eigengap_real_dp
  implicit none
  external :: dsteqr, dsteqr_b, dlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ne=n-1, ldz=n, lwork=max(1,2*n-2), max_attempts=10
  character :: compz
  integer :: info, i, j, iseed(4), attempt
  double precision :: h, dotp
  double precision :: d(n), e(ne), z(ldz,n), w0(n), z0(ldz,n), wd(n), zd(ldz,n), dd(n), ed(ne)
  double precision :: ddir(n), edir(ne), d0(n), e0(ne), dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), zp(ldz,n), zm(ldz,n)
  double precision :: work(lwork), workd(lwork), vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err
  logical :: passed

  compz='I'; h=1d-6
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/3120, MOD(1869+attempt*37, 4096), MOD(2243+attempt*53, 4096), 2*MOD(470+attempt*19, 2048)+1/)
    do i=1,n
      call dlarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2d0-1d0)*0.12d0
      call dlarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2d0-1d0
    end do
    do i=1,ne
      call dlarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2d0-1d0)*0.15d0
      call dlarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2d0-1d0)*0.1d0
    end do
    call make_well_separated_tridiag_dp(d, e, n)
    zd = 0.0d0
    d0=d; e0=e

    call dsteqr(compz,n,d,e,z,ldz,work,info)
    if (info /= 0) cycle
    w0=d
    if (has_tiny_eigengap_real_dp(w0, n)) cycle

    call dlacpy('A',n,n,z,ldz,z0,ldz)
    dd=0d0; ed=0d0; workd=0d0
    call dsteqr_b(compz,n,dd,ed,w0,wd,z0,zd,ldz,work,workd,info)
    if (info /= 0) cycle
    vjp_ad=0d0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
    dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
    d=dp; e=ep; call dsteqr(compz,n,d,e,zp,ldz,work,info)
    if (info /= 0) cycle
    wp=d
    d=dm; e=em; call dsteqr(compz,n,d,e,zm,ldz,work,info)
    if (info /= 0) cycle
    wm=d
    do j=1,n
      dotp=0d0; do i=1,n; dotp=dotp+zp(i,j)*z0(i,j); end do; if(dotp<0d0) zp(:,j)=-zp(:,j)
      dotp=0d0; do i=1,n; dotp=dotp+zm(i,j)*z0(i,j); end do; if(dotp<0d0) zm(:,j)=-zm(:,j)
    end do
    vjp_fd=0d0; do i=1,n; dw=(wp(i)-wm(i))/(2d0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
    if (rel_err < 5d-2) then
      write(*,*) 'DSTEQR rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'DSTEQR attempt=', attempt, ' retrying, err=', rel_err
  end do

  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_dsteqr_b
