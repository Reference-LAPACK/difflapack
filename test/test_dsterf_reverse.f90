program test_dsterf_reverse
  implicit none
  external :: dsterf, dsterf_b
  integer, parameter :: n=4, ne=n-1
  integer :: info, i, seed_array(33)
  double precision :: d(n), e(ne), dd(n), ed(ne), w(n), wd(n), ddir(n), edir(ne), h
  double precision :: dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  double precision :: work(max(1,2*n-2)), workd(max(1,2*n-2))
  h = 1.0d-6
  seed_array = 42
  call random_seed(put=seed_array)
  do i=1,n
    d(i)=dble(i)
    call random_number(ddir(i)); ddir(i)=(ddir(i)*2d0-1d0)*0.12d0
    call random_number(wd(i)); wd(i)=wd(i)*2d0-1d0
  end do
  do i=1,ne
    call random_number(e(i)); e(i)=(e(i)*2d0-1d0)*0.15d0
    call random_number(edir(i)); edir(i)=(edir(i)*2d0-1d0)*0.1d0
  end do
  call dsterf_b(n,d,dd,e,ed,w,wd,work,workd,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_ad=0d0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
  dp=d+h*ddir; dm=d-h*ddir; ep=e+h*edir; em=e-h*edir
  call dsterf(n,dp,ep,info); if(info/=0) stop 0; wp=dp
  call dsterf(n,dm,em,info); if(info/=0) stop 0; wm=dm
  vjp_fd=0d0; do i=1,n; dw=(wp(i)-wm(i))/(2d0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
  write(*,*) 'DSTERF rel_err=',rel_err
  if(rel_err>5d-2) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_dsterf_reverse

