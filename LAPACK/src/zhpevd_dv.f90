!  ZHPEVD_DV: vector-direction forward mode for ZHPEVD (one primal ZHPEVD).
!
!  =====================================================================
SUBROUTINE ZHPEVD_DV(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, &
     lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, lwork, lrwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  COMPLEX*16, INTENT(INOUT) :: ap(*)
  COMPLEX*16, INTENT(IN) :: apd(n*(n + 1) / 2, ndir)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  COMPLEX*16 :: work(*), workd(MAX(1, LWORK), ndir)
  DOUBLE PRECISION :: rwork(*), rworkd(MAX(1, LRWORK), ndir)
  INTEGER :: iwork(*)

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
  EXTERNAL :: ZHPEVD, ZGEMM, ZHADAMARD, LSAME

  k = n*(n + 1) / 2
  ALLOCATE(aplocal(k))
  aplocal(1:k) = ap(1:k)
  CALL ZHPEVD(JOBZ, UPLO, N, APLOCAL, W, Z, LDZ, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(aplocal)
    RETURN
  END IF

  IF (LWORK == -1 .OR. LRWORK == -1 .OR. LIWORK == -1) THEN
    ap(1:k) = aplocal(1:k)
    DEALLOCATE(aplocal)
    RETURN
  END IF

  ap(1:k) = aplocal(1:k)

  ALLOCATE(fmat(n, n))
  fmat = czero
  DO i = 1, n
    DO j = 1, n
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0D0*EPSILON(1.0D0)*MAX(ABS(w(i)), ABS(w(j)), 1.0D0)) THEN
          fmat(i, j) = DCMPLX(done/(w(j) - w(i)), dzero)
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(vhad(n, n), vhadv(n, n), fvhadv(n, n), ad_full(n, n), zd_tmp(n, n))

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

    CALL ZGEMM('C', 'N', n, n, n, cone, z, ldz, ad_full, n, czero, vhad, n)
    CALL ZGEMM('N', 'N', n, n, n, cone, vhad, n, z, ldz, czero, vhadv, n)

    DO i = 1, n
      wd(idir, i) = DBLE(vhadv(i, i))
    END DO

    CALL ZHADAMARD('N', 'N', n, n, cone, fmat, n, vhadv, n, czero, fvhadv, n)
    CALL ZGEMM('N', 'N', n, n, n, cone, z, ldz, fvhadv, n, czero, zd_tmp, n)
    DO j = 1, n
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(aplocal, fmat, vhad, vhadv, fvhadv, ad_full, zd_tmp)

END SUBROUTINE ZHPEVD_DV
