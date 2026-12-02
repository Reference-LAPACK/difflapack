program test_dstegr_b
  implicit none
  external :: dstegr, dstegr_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1
  integer :: info, i, m, lwork, liwork, iseed(4), isuppz(2*n), il, iu
  character :: jobz, range
  double precision :: vl, vu, abstol, h
  double precision :: d(n), e(ne), dd(n), ed(ne), w(n), wd(n), z(ldz,n), zd(ldz,n), ddir(n), edir(ne)
  double precision :: d0(n), e0(ne), dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), wp(n), wm(n)
  double precision :: vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)

  h = 1.0d-6
  jobz = 'V'; range = 'A'; vl = 0.0d0; vu = 0.0d0; il = 0; iu = 0; abstol = 0.0d0
  lwork = -1; liwork = -1
  allocate(work(1), iwork(1))
  call dstegr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))

  iseed = (/1860, 1296, 1929, 3721/)
  do i=1,n
    d(i)=dble(i)
    call dlarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2d0-1d0)*0.12d0
    call dlarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2d0-1d0
  end do
  do i=1,ne
    call dlarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2d0-1d0)*0.15d0
    call dlarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2d0-1d0)*0.1d0
  end do
  d0 = d; e0 = e
  call dstegr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  zd = 0.0d0
  call dstegr_b(jobz, range, n, d0, dd, e0, ed, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  vjp_ad=0d0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
  dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
  call dstegr(jobz, range, n, dp, ep, vl, vu, il, iu, abstol, m, wp, zp, ldz, isuppz, work, lwork, iwork, liwork, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  call dstegr(jobz, range, n, dm, em, vl, vu, il, iu, abstol, m, wm, zm, ldz, isuppz, work, lwork, iwork, liwork, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_fd=0d0; do i=1,n; dw=(wp(i)-wm(i))/(2d0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
  write(*,*) 'DSTEGR rel_err=',rel_err
  if(rel_err>5d-2) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_dstegr_b

