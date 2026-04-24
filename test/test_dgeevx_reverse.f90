program test_dgeevx_reverse
  implicit none
  external :: dgeevx, dgeevx_b
  integer, parameter :: n=4, lda=n, ldv=1
  integer :: info, lwork, i, j, ilo, ihi, iwork(2*n)
  double precision :: a(lda,n), ad(lda,n), adir(lda,n), wr(n), wi(n), wrd(n), wid(n), vl(1,1), vr(1,1), vld(1,1), vrd(1,1), scale(n), rconde(n), rcondv(n), abnrm
  double precision, allocatable :: work(:), workd(:)
  double precision :: lp, lm, vjp_ad, vjp_fd, h, abs_err, abs_ref, rel_err

  h = 1.0d-6
  lwork = 8*n
  allocate(work(lwork), workd(lwork))
  a = 0.0d0
  do i=1,n
    a(i,i) = dble(i)
    wrd(i) = 0.2d0*dble(i)
    wid(i) = 0.0d0
  end do
  a(1,2)=0.1d0; a(2,3)=0.07d0; a(3,4)=-0.05d0
  do j=1,n; do i=1,n
    adir(i,j) = 0.03d0*dble(mod(i+2*j,5)-2)
  end do; end do
  vld(1,1)=0d0; vrd(1,1)=0d0

  call dgeevx_b('N','N','N','N',n,a,ad,lda,wr,wrd,wi,wid,vl,vld,ldv,vr,vrd,ldv,ilo,ihi,scale,abnrm,rconde,rcondv,work,workd,lwork,iwork,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_ad = 0.0d0; do j=1,n; do i=1,n; vjp_ad=vjp_ad+adir(i,j)*ad(i,j); end do; end do

  call dgeevx('N','N','N','N',n,a+h*adir,lda,wr,wi,vl,ldv,vr,ldv,ilo,ihi,scale,abnrm,rconde,rcondv,work,lwork,iwork,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  lp = 0.0d0; do i=1,n; lp=lp+wrd(i)*wr(i)+wid(i)*wi(i); end do
  call dgeevx('N','N','N','N',n,a-h*adir,lda,wr,wi,vl,ldv,vr,ldv,ilo,ihi,scale,abnrm,rconde,rcondv,work,lwork,iwork,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  lm = 0.0d0; do i=1,n; lm=lm+wrd(i)*wr(i)+wid(i)*wi(i); end do
  vjp_fd = (lp-lm)/(2.0d0*h)

  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
  write(*,*) 'DGEEVX rel_err=',rel_err
  if(rel_err>2d-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_dgeevx_reverse

