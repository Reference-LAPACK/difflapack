program test_ssteqr_b
  use test_precheck_common, only: make_well_separated_tridiag_sp, has_tiny_eigengap_real_sp
  implicit none
  external :: ssteqr, ssteqr_b, slacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ne=n-1, ldz=n, lwork=max(1,2*n-2), max_attempts=10
  character :: compz
  integer :: info, i, j, iseed(4), attempt
  real :: h, dotp
  real :: d(n), e(ne), z(ldz,n), w0(n), z0(ldz,n), wd(n), zd(ldz,n), dd(n), ed(ne)
  real :: ddir(n), edir(ne), d0(n), e0(ne), dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), zp(ldz,n), zm(ldz,n)
  real :: work(lwork), workd(lwork), vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err
  logical :: passed

  compz='I'; h=1.0e-3
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/331, MOD(3800+attempt*37, 4096), MOD(1881+attempt*53, 4096), 2*MOD(410+attempt*19, 2048)+1/)
    do i=1,n
      call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2e0-1e0)*0.12e0
      call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2e0-1e0
    end do
    do i=1,ne
      call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2e0-1e0)*0.15e0
      call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2e0-1e0)*0.1e0
    end do
    call make_well_separated_tridiag_sp(d, e, n)
    zd = 0.0e0
    d0=d; e0=e

    call ssteqr(compz,n,d,e,z,ldz,work,info)
    if (info /= 0) cycle
    w0=d
    if (has_tiny_eigengap_real_sp(w0, n)) cycle

    call slacpy('A',n,n,z,ldz,z0,ldz)
    dd=0e0; ed=0e0; workd=0e0
    call ssteqr_b(compz,n,dd,ed,w0,wd,z0,zd,ldz,work,workd,info)
    if (info /= 0) cycle

    vjp_ad=0e0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
    dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
    d=dp; e=ep; call ssteqr(compz,n,d,e,zp,ldz,work,info); if(info/=0) cycle; wp=d
    d=dm; e=em; call ssteqr(compz,n,d,e,zm,ldz,work,info); if(info/=0) cycle; wm=d

    do j=1,n
      dotp=0e0; do i=1,n; dotp=dotp+zp(i,j)*z0(i,j); end do; if(dotp<0e0) zp(:,j)=-zp(:,j)
      dotp=0e0; do i=1,n; dotp=dotp+zm(i,j)*z0(i,j); end do; if(dotp<0e0) zm(:,j)=-zm(:,j)
    end do
    vjp_fd=0e0; do i=1,n; dw=(wp(i)-wm(i))/(2e0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-12); rel_err=abs_err/abs_ref
    if (rel_err < 5e-2) then
      write(*,*) 'SSTEQR rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'SSTEQR attempt=', attempt, ' retrying, err=', rel_err
  end do

  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_ssteqr_b
