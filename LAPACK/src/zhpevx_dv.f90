!  ZHPEVX_DV: vector-direction forward mode for ZHPEVX (one primal ZHPEVX).
!
!  =====================================================================
SUBROUTINE ZHPEVX_DV(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, &
     abstol, m, w, wd, z, zd, ldz, work, workd, rwork, rworkd, iwork, ifail, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, ldz, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(5*n), ifail(n)
  COMPLEX*16, INTENT(INOUT) :: ap(*)
  COMPLEX*16, INTENT(IN) :: apd(n*(n + 1) / 2, ndir)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  COMPLEX*16 :: work(2*n), workd(ndir, 2*n)
  DOUBLE PRECISION :: rwork(7*n), rworkd(ndir, 7*n)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, k

!     .. Local Arrays ..
  COMPLEX*16, DIMENSION(:), ALLOCATABLE :: aplocal
  COMPLEX*16, DIMENSION(:, :), ALLOCATABLE :: ad_full, fmat
  COMPLEX*16, DIMENSION(:, :), ALLOCATABLE :: vhad, vhadv, fvhadv, zd_tmp

!     .. Parameters ..
  COMPLEX*16, PARAMETER :: czero = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: cone = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: dzero = 0.0D0
  DOUBLE PRECISION, PARAMETER :: done = 1.0D0

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: ZHPEVX, ZGEMM, ZHADAMARD, LSAME

  k = n*(n + 1) / 2
  ALLOCATE(aplocal(k))
  aplocal(1:k) = ap(1:k)
  CALL ZHPEVX(JOBZ, RANGE, UPLO, N, APLOCAL, VL, VU, IL, IU, &
       ABSTOL, M, W, Z, LDZ, WORK, RWORK, IWORK, IFAIL, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(aplocal)
    RETURN
  END IF

  ap(1:k) = aplocal(1:k)

  ALLOCATE(fmat(m, m))
  fmat = czero
  DO i = 1, m
    DO j = 1, m
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0D0*EPSILON(1.0D0)*MAX(ABS(w(i)), ABS(w(j)), 1.0D0)) THEN
          fmat(i, j) = DCMPLX(done/(w(j) - w(i)), dzero)
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(vhad(m, n), vhadv(m, m), fvhadv(m, m), ad_full(n, n), zd_tmp(n, m))

  DO idir = 1, ndir
    ad_full = czero
    k = 1
    IF (LSAME(uplo, 'U')) THEN
      DO j = 1, n
        DO i = 1, j
          ad_full(i, j) = apd(k, idir)
          ad_full(j, i) = CONJG(apd(k, idir))
          k = k + 1
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = j, n
          ad_full(i, j) = apd(k, idir)
          ad_full(j, i) = CONJG(apd(k, idir))
          k = k + 1
        END DO
      END DO
    END IF

    CALL ZGEMM('C', 'N', m, n, n, cone, z, ldz, ad_full, n, czero, vhad, m)
    CALL ZGEMM('N', 'N', m, m, n, cone, vhad, m, z, ldz, czero, vhadv, m)

    DO i = 1, m
      wd(idir, i) = DBLE(vhadv(i, i))
    END DO

    CALL ZHADAMARD('N', 'N', m, m, cone, fmat, m, vhadv, m, czero, fvhadv, m)
    CALL ZGEMM('N', 'N', n, m, m, cone, z, ldz, fvhadv, m, czero, zd_tmp, n)
    DO j = 1, m
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(aplocal, fmat, vhad, vhadv, fvhadv, ad_full, zd_tmp)

END SUBROUTINE ZHPEVX_DV
