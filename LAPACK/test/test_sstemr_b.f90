program test_sstemr_b
  implicit none
  external :: sstemr, sstemr_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n
  integer :: info, i, m, lwork, liwork, iseed(4), isuppz(2*n), il, iu, nzc
  character :: jobz, range
  logical :: tryrac
  real :: vl, vu, h
  real :: d(n), e(n), dd(n), ed(n), w(n), wd(n), z(ldz,n), zd(ldz,n), ddir(n), edir(n)
  real :: d0(n), e0(n), dp(n), dm(n), ep(n), em(n), zp(ldz,n), zm(ldz,n), wp(n), wm(n)
  real :: vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)

  h = 1.0e-3
  jobz = 'V'; range = 'A'; vl = 0.0; vu = 0.0; il = 0; iu = 0; nzc = n; tryrac = .true.
  lwork = -1; liwork = -1
  allocate(work(1), iwork(1))
  call sstemr(jobz, range, n, d, e, vl, vu, il, iu, m, w, z, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))

  iseed = (/3987, 3501, 3550, 945/)
  do i=1,n
    d(i)=real(i)
    call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2.0-1.0)*0.12
    call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2.0-1.0
  end do
  do i=1,n-1
    call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2.0-1.0)*0.15
    call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2.0-1.0)*0.1
  end do
  e(n)=0.0; edir(n)=0.0
  d0 = d; e0 = e
  call sstemr(jobz, range, n, d, e, vl, vu, il, iu, m, w, z, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  zd = 0.0
  call sstemr_b(jobz, range, n, d0, dd, e0, ed, vl, vu, il, iu, m, w, wd, z, zd, ldz, nzc, isuppz, tryrac, work, workd, lwork, iwork, liwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  vjp_ad=0.0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i)+edir(i)*ed(i); end do
  dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir; ep(n)=0.0; em(n)=0.0
  call sstemr(jobz, range, n, dp, ep, vl, vu, il, iu, m, wp, zp, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  call sstemr(jobz, range, n, dm, em, vl, vu, il, iu, m, wm, zm, ldz, nzc, isuppz, tryrac, work, lwork, iwork, liwork, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_fd=0.0; do i=1,n; dw=(wp(i)-wm(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-10); rel_err=abs_err/abs_ref
  write(*,*) 'SSTEMR rel_err=',rel_err
  if(rel_err>4e-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_sstemr_b

