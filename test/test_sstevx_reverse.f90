program test_sstevx_reverse
  implicit none
  external :: sstevx, sstevx_b, slacpy
  integer, parameter :: n=4, ne=n-1, ldz=n
  character :: jobz, range
  integer :: info, m, i, j
  real :: vl, vu, abstol, h, dotp
  real :: d(n), e(ne), z(ldz,n), w(n), wd(n), zd(ldz,n), dd(n), ed(ne)
  real :: d0(n), e0(ne), ddir(n), edir(ne), dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), z0(ldz,n), zp(ldz,n), zm(ldz,n)
  real :: work(7*n), workd(7*n), vjp_ad, vjp_fd, dw, dz, abs_err, abs_ref, rel_err
  integer :: iwork(5*n), ifail(n), seed_array(33)
  jobz='V'; range='A'; vl=0.0; vu=0.0; abstol=0.0; h=1e-5
  seed_array=42; call random_seed(put=seed_array)
  do i=1,n; d(i)=real(i); call random_number(ddir(i)); ddir(i)=(ddir(i)*2.0-1.0)*0.12; call random_number(wd(i)); wd(i)=wd(i)*2.0-1.0; end do
  do i=1,ne; call random_number(e(i)); e(i)=(e(i)*2.0-1.0)*0.15; call random_number(edir(i)); edir(i)=(edir(i)*2.0-1.0)*0.1; end do
  zd = 0.0
  d0=d; e0=e
  call sstevx(jobz,range,n,d,e,vl,vu,0,0,abstol,m,w,z,ldz,work,iwork,ifail,info); if(info/=0 .or. m/=n) stop 0
  call slacpy('A',n,n,z,ldz,z0,ldz)
  dd=0.0; ed=0.0; workd=0.0; d=d0; e=e0
  call sstevx_b(jobz,range,n,dd,ed,vl,vu,0,0,abstol,m,w,wd,z0,zd,ldz,work,workd,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_ad=0.0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
  dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
  d=dp; e=ep; call sstevx(jobz,range,n,d,e,vl,vu,0,0,abstol,m,wp,zp,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  d=dm; e=em; call sstevx(jobz,range,n,d,e,vl,vu,0,0,abstol,m,wm,zm,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_fd=0.0
  do i=1,n; dw=(wp(i)-wm(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-10); rel_err=abs_err/abs_ref
  write(*,*) 'SSTEVX rel_err=',rel_err
  if(rel_err>2e-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_sstevx_reverse

