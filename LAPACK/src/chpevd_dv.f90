!  CHPEVD_DV: vector-direction forward mode for CHPEVD (one primal CHPEVD).
!
!  =====================================================================
SUBROUTINE CHPEVD_DV(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, &
     lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, lwork, lrwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  COMPLEX, INTENT(INOUT) :: ap(*)
  COMPLEX, INTENT(IN) :: apd(n*(n + 1) / 2, ndir)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(MAX(1, LRWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, k

!     .. Local Arrays ..
  COMPLEX, DIMENSION(:), ALLOCATABLE :: aplocal
  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: ad_full, fmat
  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: vhad, vhadv, fvhadv, zd_tmp

!     .. Parameters ..
  COMPLEX, PARAMETER :: czero = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: cone = (1.0E0, 0.0E0)

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: CHPEVD, CGEMM, CHADAMARD, LSAME

  k = n*(n + 1) / 2
  ALLOCATE(aplocal(k))
  aplocal(1:k) = ap(1:k)
  CALL CHPEVD(JOBZ, UPLO, N, APLOCAL, W, Z, LDZ, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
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
        IF (ABS(w(j) - w(i)) > 1.0E0*EPSILON(1.0E0)*MAX(ABS(w(i)), ABS(w(j)), 1.0E0)) THEN
          fmat(i, j) = CMPLX(1.0E0/(w(j) - w(i)), 0.0E0)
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

    CALL CGEMM('C', 'N', n, n, n, cone, z, ldz, ad_full, n, czero, vhad, n)
    CALL CGEMM('N', 'N', n, n, n, cone, vhad, n, z, ldz, czero, vhadv, n)

    DO i = 1, n
      wd(idir, i) = REAL(vhadv(i, i))
    END DO

    CALL CHADAMARD('N', 'N', n, n, cone, fmat, n, vhadv, n, czero, fvhadv, n)
    CALL CGEMM('N', 'N', n, n, n, cone, z, ldz, fvhadv, n, czero, zd_tmp, n)
    DO j = 1, n
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(aplocal, fmat, vhad, vhadv, fvhadv, ad_full, zd_tmp)

END SUBROUTINE CHPEVD_DV
