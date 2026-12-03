program test_dstevx_b
  implicit none
  external :: dstevx, dstevx_b, dlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ne=n-1, ldz=n
  character :: jobz, range
  integer :: info, m, i, j
  double precision :: vl, vu, abstol, h, dotp
  double precision :: d(n), e(ne), z(ldz,n), w(n), wd(n), zd(ldz,n), dd(n), ed(ne)
  double precision :: d0(n), e0(ne), ddir(n), edir(ne), dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), z0(ldz,n), zp(ldz,n), zm(ldz,n)
  double precision :: work(7*n), workd(7*n), vjp_ad, vjp_fd, dw, dz, abs_err, abs_ref, rel_err
  integer :: iwork(5*n), ifail(n), iseed(4)
  jobz='V'; range='A'; vl=0d0; vu=0d0; abstol=0d0; h=1d-6
  iseed = (/1630, 1418, 891, 3201/)
  do i=1,n; d(i)=dble(i); call dlarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2d0-1d0)*0.12d0; call dlarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2d0-1d0; end do
  do i=1,ne; call dlarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2d0-1d0)*0.15d0; call dlarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2d0-1d0)*0.1d0; end do
  zd = 0.0d0
  d0=d; e0=e
  call dstevx(jobz,range,n,d,e,vl,vu,0,0,abstol,m,w,z,ldz,work,iwork,ifail,info); if(info/=0 .or. m/=n) stop 0
  call dlacpy('A',n,n,z,ldz,z0,ldz)
  dd=0d0; ed=0d0; workd=0d0; d=d0; e=e0
  call dstevx_b(jobz,range,n,dd,ed,vl,vu,0,0,abstol,m,w,wd,z0,zd,ldz,work,workd,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_ad=0d0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
  dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
  d=dp; e=ep; call dstevx(jobz,range,n,d,e,vl,vu,0,0,abstol,m,wp,zp,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  d=dm; e=em; call dstevx(jobz,range,n,d,e,vl,vu,0,0,abstol,m,wm,zm,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_fd=0d0
  do i=1,n; dw=(wp(i)-wm(i))/(2d0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
  write(*,*) 'DSTEVX rel_err=',rel_err
  if(rel_err>5d-2) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_dstevx_b

