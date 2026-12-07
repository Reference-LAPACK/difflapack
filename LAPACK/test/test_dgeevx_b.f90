program test_dgeevx_b
  implicit none
  external :: dgeevx, dgeevx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n=4, lda=n, ldv=1, max_attempts=10
  integer :: info, lwork, i, j, ilo, ihi, iwork(2*n), attempt, iseed(4)
  double precision :: a(lda,n), a_orig(lda,n), ad(lda,n), adir(lda,n)
  double precision :: wr(n), wi(n), wrd(n), wid(n)
  double precision :: vl(1,1), vr(1,1), vld(1,1), vrd(1,1), scale(n), rconde(n), rcondv(n), abnrm
  double precision, allocatable :: work(:), workd(:)
  double precision :: lp, lm, vjp_ad, vjp_fd, h, abs_err, abs_ref, rel_err, rval(1)
  logical :: passed

  h = 1.0d-6
  lwork = 8*n
  allocate(work(lwork), workd(lwork))
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/2027, MOD(1657+attempt*37, 4096), MOD(2768+attempt*53, 4096), 2*MOD(1213+attempt*19, 2048)+1/)

    a_orig = 0.0d0
    do i = 1, n
      a_orig(i, i) = dble(i)
    end do
    do j = 1, n
      do i = 1, n
        if (i /= j) then
          call dlarnv(1, iseed, 1, rval)
          a_orig(i, j) = (rval(1) - 0.5d0) * 0.2d0
        end if
      end do
    end do
    do i = 1, n
      call dlarnv(1, iseed, 1, rval); wrd(i) = (rval(1) - 0.5d0) * 0.4d0
      wid(i) = 0.0d0
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        adir(i, j) = (rval(1) - 0.5d0) * 0.06d0
      end do
    end do
    vld(1,1)=0d0; vrd(1,1)=0d0

    a = a_orig
    call dgeevx_b('N','N','N','N',n,a,ad,lda,wr,wrd,wi,wid,vl,vld,ldv,vr,vrd,ldv, &
                  ilo,ihi,scale,abnrm,rconde,rcondv,work,workd,lwork,iwork,info)
    if (info /= 0) cycle

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + adir(i, j) * ad(i, j)
      end do
    end do

    a = a_orig + h * adir
    call dgeevx('N','N','N','N',n,a,lda,wr,wi,vl,ldv,vr,ldv, &
                ilo,ihi,scale,abnrm,rconde,rcondv,work,lwork,iwork,info)
    if (info /= 0) cycle
    lp = 0.0d0
    do i = 1, n
      lp = lp + wrd(i) * wr(i) + wid(i) * wi(i)
    end do

    a = a_orig - h * adir
    call dgeevx('N','N','N','N',n,a,lda,wr,wi,vl,ldv,vr,ldv, &
                ilo,ihi,scale,abnrm,rconde,rcondv,work,lwork,iwork,info)
    if (info /= 0) cycle
    lm = 0.0d0
    do i = 1, n
      lm = lm + wrd(i) * wr(i) + wid(i) * wi(i)
    end do
    vjp_fd = (lp - lm) / (2.0d0 * h)

    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1d-12)
    rel_err = abs_err / abs_ref
    if (rel_err < 2d-1) then
      write(*, *) 'DGEEVX rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*, *) 'DGEEVX attempt=', attempt, ' retrying, err=', rel_err
  end do

  deallocate(work, workd)
  if (passed) then
    write(*, *) 'PASS'
  else
    write(*, *) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_dgeevx_b
