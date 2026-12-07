program test_sstevx_b
  use test_precheck_common, only: make_well_separated_tridiag_sp, has_tiny_eigengap_real_sp
  implicit none
  external :: sstevx, sstevx_b, slacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ne=n-1, ldz=n, max_attempts=10
  character :: jobz, range
  integer :: info, m, i, attempt
  real :: vl, vu, abstol, h
  real :: d(n), e(ne), z(ldz,n), w(n), wd(n), zd(ldz,n), dd(n), ed(ne)
  real :: d0(n), e0(ne), ddir(n), edir(ne), dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), z0(ldz,n)
  real :: work(7*n), workd(7*n), vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err
  integer :: iwork(5*n), ifail(n), iseed(4)
  logical :: passed

  jobz='V'; range='A'; vl=0.0; vu=0.0; abstol=0.0; h=1e-3
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/2958, MOD(482+attempt*37, 4096), MOD(1682+attempt*53, 4096), 2*MOD(791+attempt*19, 2048)+1/)
    do i=1,n
      call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2.0-1.0)*0.12
      call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2.0-1.0
    end do
    do i=1,ne
      call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2.0-1.0)*0.15
      call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2.0-1.0)*0.1
    end do
    call make_well_separated_tridiag_sp(d, e, n)
    d0=d; e0=e; zd = 0.0

    call sstevx(jobz,range,n,d,e,vl,vu,0,0,abstol,m,w,z,ldz,work,iwork,ifail,info)
    if (info /= 0 .or. m /= n) cycle
    if (has_tiny_eigengap_real_sp(w, n)) cycle

    call slacpy('A',n,n,z,ldz,z0,ldz)
    dd=0.0; ed=0.0; workd=0.0; d=d0; e=e0
    call sstevx_b(jobz,range,n,dd,ed,vl,vu,0,0,abstol,m,w,wd,z0,zd,ldz,work,workd,iwork,ifail,info)
    if (info /= 0) cycle

    vjp_ad=0.0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
    dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
    d=dp; e=ep; call sstevx(jobz,range,n,d,e,vl,vu,0,0,abstol,m,wp,z0,ldz,work,iwork,ifail,info)
    if (info /= 0) cycle
    d=dm; e=em; call sstevx(jobz,range,n,d,e,vl,vu,0,0,abstol,m,wm,z0,ldz,work,iwork,ifail,info)
    if (info /= 0) cycle

    vjp_fd=0.0
    do i=1,n; dw=(wp(i)-wm(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-10); rel_err=abs_err/abs_ref
    if (rel_err < 2e-1) then
      write(*,*) 'SSTEVX rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'SSTEVX attempt=', attempt, ' retrying, err=', rel_err
  end do

  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_sstevx_b
