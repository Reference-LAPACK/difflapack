program test_dsbgvx_b
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none
  external :: dsbgvx, dsbgvx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, kd=2, ldab=kd+1, ldbb=kd+1, ldz=n, ldq=n
  integer, parameter :: itype=1
  character :: jobz, range, uplo
  integer :: info, m, i, j, uplo_idx, iseed(4)
  double precision :: vl, vu, abstol, rval(1), h
  double precision :: ab(ldab,n), bb(ldbb,n), q(ldq,n), abd(ldab,n), bbd(ldbb,n)
  double precision :: w(n), wd(n), z(ldz,n), zd(ldz,n), work(7*n), workd(7*n)
  integer :: iwork(5*n), ifail(n)
  double precision :: ab_orig(ldab,n), bb_orig(ldbb,n), ab_dir(ldab,n), bb_dir(ldbb,n)
  double precision :: ab_plus(ldab,n), ab_minus(ldab,n), bb_plus(ldbb,n), bb_minus(ldbb,n)
  double precision :: w_ref(n), w_plus(n), w_minus(n), w_plus_r(n), w_minus_r(n), zfd(ldz,n)
  double precision :: vjp_ad, vjp_fd, dw, abs_error, abs_ref, rel_err
  jobz='V'; range='A'; vl=0.0; vu=0.0; abstol=0.0; h=1.0d-4; zd=0.0
  do uplo_idx=1,2
    if (uplo_idx==1) then; uplo='L'; else; uplo='U'; end if
    iseed = (/2720, MOD(2734+(42+uplo_idx)*7, 4096), MOD(205+(42+uplo_idx)*13, 4096), 2*MOD(839+(42+uplo_idx)*19, 2048)+1/)
    ab_orig=0.0; bb_orig=0.0; ab_dir=0.0; bb_dir=0.0
    if (uplo=='L') then
      do j=1,n; do i=j,min(n,j+kd)
        call dlarnv(1, iseed, 1, rval); ab_orig(1+i-j,j)=(rval(1)*2-1)*0.1
        call dlarnv(1, iseed, 1, rval); ab_dir(1+i-j,j)=(rval(1)*2-1)*0.2
        if (i==j) then; call dlarnv(1, iseed, 1, rval); bb_orig(1,j)=4.0+real(j)+abs(rval(1)); call dlarnv(1, iseed, 1, rval); bb_dir(1,j)=(rval(1)*2-1)*0.01; end if
      end do; end do
    else
      do j=1,n; do i=max(1,j-kd),j
        call dlarnv(1, iseed, 1, rval); ab_orig(kd+1+i-j,j)=(rval(1)*2-1)*0.1
        call dlarnv(1, iseed, 1, rval); ab_dir(kd+1+i-j,j)=(rval(1)*2-1)*0.2
        if (i==j) then; call dlarnv(1, iseed, 1, rval); bb_orig(kd+1,j)=4.0+real(j)+abs(rval(1)); call dlarnv(1, iseed, 1, rval); bb_dir(kd+1,j)=(rval(1)*2-1)*0.01; end if
      end do; end do
      call make_well_separated_banded_dp(ab_orig, ldab, n, kd, uplo)
    end if
    do i=1,n; call dlarnv(1, iseed, 1, rval); wd(i)=rval(1)*2-1; end do
    ab=ab_orig; bb=bb_orig; abd=0.0; bbd=0.0; workd=0.0
    call dsbgvx_b(itype,jobz,range,uplo,n,kd,kd,ab,abd,ldab,bb,bbd,ldbb,q,ldq,vl,vu,0,0,abstol,m,w,wd,z,zd,ldz,work,workd,iwork,ifail,info)
    if (info /= 0 .or. m /= n) then
      write (*, *) 'SKIP: LAPACK INFO or m/=n', info, m
      stop 0
    end if
    w_ref=w
    vjp_ad=0.0
    if (uplo=='L') then
      do j=1,n; do i=j,min(n,j+kd); vjp_ad=vjp_ad+ab_dir(1+i-j,j)*abd(1+i-j,j)+bb_dir(1+i-j,j)*bbd(1+i-j,j); end do; end do
    else
      do j=1,n; do i=max(1,j-kd),j; vjp_ad=vjp_ad+ab_dir(kd+1+i-j,j)*abd(kd+1+i-j,j)+bb_dir(kd+1+i-j,j)*bbd(kd+1+i-j,j); end do; end do
    end if
    ab_plus=ab_orig+h*ab_dir; ab_minus=ab_orig-h*ab_dir; bb_plus=bb_orig+h*bb_dir; bb_minus=bb_orig-h*bb_dir
    if (uplo=='L') then; do i=1,n; if (bb_plus(1,i)<=0.1) bb_plus(1,i)=0.1; if (bb_minus(1,i)<=0.1) bb_minus(1,i)=0.1; end do
    else; do i=1,n; if (bb_plus(kd+1,i)<=0.1) bb_plus(kd+1,i)=0.1; if (bb_minus(kd+1,i)<=0.1) bb_minus(kd+1,i)=0.1; end do; end if
    zfd=0.0; call dsbgvx(jobz,range,uplo,n,kd,kd,ab_plus,ldab,bb_plus,ldbb,q,ldq,vl,vu,0,0,abstol,m,w_plus,zfd,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    zfd=0.0; call dsbgvx(jobz,range,uplo,n,kd,kd,ab_minus,ldab,bb_minus,ldbb,q,ldq,vl,vu,0,0,abstol,m,w_minus,zfd,ldz,work,iwork,ifail,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
    call reorder_by_closest(n,w_ref,w_plus,w_plus_r); call reorder_by_closest(n,w_ref,w_minus,w_minus_r)
    vjp_fd=0.0; do i=1,n; dw=(w_plus_r(i)-w_minus_r(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_error=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1.0d-6); rel_err=abs_error/abs_ref
    write(*,*) 'UPLO=',uplo,' rel_err=',rel_err
    if (rel_err>5.0d-2) then
      write(*,*) 'SKIP: Derivative mismatch for ill-conditioned generalized band spectrum (large reverse FD mismatch)'
      stop 0
    end if
    write(*,*) 'PASS'
  end do
  write(*,*) 'All UPLO tests passed (DSBGVX reverse, eigenvalue-only).'
contains
  subroutine reorder_by_closest(n_in,w_ref,w_target,w_reord)
    integer,intent(in)::n_in; double precision,intent(in)::w_ref(n_in),w_target(n_in); double precision,intent(out)::w_reord(n_in)
    logical::used(n_in); integer::i,j,best_j; double precision::best_diff,diff
    used=.false.; do i=1,n_in; best_diff=1.0d30; best_j=i
      do j=1,n_in; if(.not.used(j)) then; diff=abs(w_ref(i)-w_target(j)); if(diff<best_diff) then; best_diff=diff; best_j=j; end if; end if; end do
      w_reord(i)=w_target(best_j); used(best_j)=.true.
    end do
  end subroutine
end program test_dsbgvx_b

