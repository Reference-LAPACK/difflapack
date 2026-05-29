program test_zhpgv_direct
  implicit none
  integer, parameter :: n = 4
  integer, parameter :: npacked = n*(n+1)/2
  integer, parameter :: ldz = n
  integer :: itype = 1
  COMPLEX*16 :: ap(npacked), bp(npacked)
  DOUBLE PRECISION :: w(n)
  COMPLEX*16 :: z(ldz, n)
  COMPLEX*16, allocatable :: work(:)
  DOUBLE PRECISION, allocatable :: rwork(:)
  integer :: info, lwork
  integer :: i, j, k
  DOUBLE PRECISION :: rval, rval2
  
  lwork = 8*n
  allocate(work(lwork), rwork(3*n))
  
  ! Generate simple test matrices
  k = 1
  do j = 1, n
    do i = j, n
      if (i == j) then
        ap(k) = dcmplx(1.0d0 + 0.1d0 * i, 0.0d0)
        bp(k) = dcmplx(1.0d0 + 0.2d0 * i, 0.0d0)
      else
        ap(k) = dcmplx(0.1d0, 0.0d0)
        bp(k) = dcmplx(0.05d0, 0.0d0)
      end if
      k = k + 1
    end do
  end do
  
  write(*,*) 'Calling ZHPGV directly with ITYPE=', itype
  call zhpgv(itype, 'V', 'L', n, ap, bp, w, z, ldz, work, rwork, info)
  write(*,*) 'INFO =', info
  if (info == 0) then
    write(*,*) 'SUCCESS: ZHPGV completed'
  else
    write(*,*) 'ERROR: ZHPGV failed'
  end if
end program test_zhpgv_direct
