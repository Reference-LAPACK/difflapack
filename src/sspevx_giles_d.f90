!  SSPEVX_D: Forward-mode differentiated SSPEVX (Single precision, Packed, Expert driver)
!
!  =====================================================================
SUBROUTINE SSPEVX_D(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, &
& abstol, m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, ldz, n
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(*), ifail(*)
  REAL, INTENT(INOUT) :: ap(*)
  REAL, INTENT(IN) :: apd(*)
  REAL, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  REAL :: work(*), workd(*)

!     .. Local Scalars ..
  INTEGER :: i, j, k

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: AD_full, Fmat
  REAL, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: SSPEVX, SGEMM, SHADAMARD, LSAME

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

  CALL SSPEVX(JOBZ, RANGE, UPLO, N, AP, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ALLOCATE(Fmat(M, M))
  Fmat = 0.0e0
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        Fmat(i, j) = 1.0e0 / (W(j) - W(i))
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(M, N))
  CALL SGEMM('T', 'N', M, N, N, 1.0e0, Z, LDZ, AD_full, N, 0.0e0, VtAd, M)

  ALLOCATE(VtAdV(M, M))
  CALL SGEMM('N', 'N', M, M, N, 1.0e0, VtAd, M, Z, LDZ, 0.0e0, VtAdV, M)

  DO i = 1, M
    WD(i) = VtAdV(i, i)
  END DO

  ALLOCATE(FVtAdV(M, M))
  CALL SHADAMARD('N', 'N', M, M, 1.0e0, Fmat, M, VtAdV, M, 0.0e0, FVtAdV, M)
  CALL SGEMM('N', 'N', N, M, M, 1.0e0, Z, LDZ, FVtAdV, M, 0.0e0, ZD, LDZ)

  DEALLOCATE(AD_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE SSPEVX_D



