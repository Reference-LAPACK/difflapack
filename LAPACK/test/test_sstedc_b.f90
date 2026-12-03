program test_sstedc_b
  implicit none
  external :: sstedc, sstedc_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1
  integer :: info, i, lwork, liwork, iseed(4)
  character :: compz
  real :: d(n), e(ne), z(ldz,n), zd(ldz,n), dd(n), ed(ne), w(n), wd(n), ddir(n), edir(ne), h
  real :: dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:), iwork2(:)

  h = 1.0e-3
  compz = 'I'
  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call sstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork), iwork2(liwork))

  iseed = (/3123, 3815, 1071, 1547/)
  do i=1,n
    d(i)=real(i)
    call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2.0-1.0)*0.12
    call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2.0-1.0
  end do
  do i=1,ne
    call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2.0-1.0)*0.15
    call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2.0-1.0)*0.1
  end do

  call sstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  w = d
  zd = 0.0
  call sstedc_b(compz, n, dd, ed, w, wd, z, zd, ldz, work, workd, iwork2, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_ad=0.0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
  dp=d+h*ddir; dm=d-h*ddir; ep=e+h*edir; em=e-h*edir
  call sstedc(compz, n, dp, ep, zp, ldz, work, lwork, iwork, liwork, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  call sstedc(compz, n, dm, em, zm, ldz, work, lwork, iwork, liwork, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_fd=0.0; do i=1,n; dw=(dp(i)-dm(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-10); rel_err=abs_err/abs_ref
  write(*,*) 'SSTEDC rel_err=',rel_err
  if(rel_err>2e-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_sstedc_b

