!  SSPEVD_D: Forward-mode differentiated SSPEVD (Single precision, Packed, Divide and Conquer)
!
!  =====================================================================
SUBROUTINE SSPEVD_D(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, &
&                   lwork, iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, lwork, liwork, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: ap(*)
  REAL, INTENT(IN) :: apd(*)
  REAL, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  REAL :: work(*), workd(*)
  INTEGER :: iwork(*)

!     .. Local Scalars ..
  INTEGER :: i, j, k

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: AD_full, Fmat
  REAL, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: SSPEVD, SGEMM, SHADAMARD, LSAME

!     .. Executable Statements ..

  ALLOCATE(AD_full(N, N))
  AD_full = 0.0e0
  k = 1
  IF (LSAME(UPLO, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        AD_full(i, j) = APD(k)
        AD_full(j, i) = APD(k)
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        AD_full(i, j) = APD(k)
        AD_full(j, i) = APD(k)
        k = k + 1
      END DO
    END DO
  END IF

  CALL SSPEVD(JOBZ, UPLO, N, AP, W, Z, LDZ, WORK, LWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ALLOCATE(Fmat(N, N))
  Fmat = 0.0e0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = 1.0e0 / (W(j) - W(i))
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(N, N))
  CALL SGEMM('T', 'N', N, N, N, 1.0e0, Z, LDZ, AD_full, N, 0.0e0, VtAd, N)

  ALLOCATE(VtAdV(N, N))
  CALL SGEMM('N', 'N', N, N, N, 1.0e0, VtAd, N, Z, LDZ, 0.0e0, VtAdV, N)

  DO i = 1, N
    WD(i) = VtAdV(i, i)
  END DO

  ALLOCATE(FVtAdV(N, N))
  CALL SHADAMARD('N', 'N', N, N, 1.0e0, Fmat, N, VtAdV, N, 0.0e0, FVtAdV, N)
  CALL SGEMM('N', 'N', N, N, N, 1.0e0, Z, LDZ, FVtAdV, N, 0.0e0, ZD, LDZ)

  DEALLOCATE(AD_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE SSPEVD_D



