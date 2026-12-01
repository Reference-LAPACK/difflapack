!  DSPEV_D: Forward-mode differentiated DSPEV (Packed storage)
!  =====================================================================
SUBROUTINE DSPEV_D(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, n
  INTEGER, INTENT(OUT) :: info

  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(IN) :: apd(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)

  INTEGER :: i, j, k

  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: AD_full, Fmat
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

  LOGICAL :: LSAME
  EXTERNAL :: DSPEV, DGEMM, DHADAMARD, LSAME

  ALLOCATE(AD_full(N, N))
  AD_full = 0.0d0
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

  CALL DSPEV(JOBZ, UPLO, N, AP, W, Z, LDZ, WORK, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ALLOCATE(Fmat(N, N))
  Fmat = 0.0d0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = 1.0d0 / (W(j) - W(i))
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(N, N))
  CALL DGEMM('T', 'N', N, N, N, 1.0d0, Z, LDZ, AD_full, N, 0.0d0, VtAd, N)

  ALLOCATE(VtAdV(N, N))
  CALL DGEMM('N', 'N', N, N, N, 1.0d0, VtAd, N, Z, LDZ, 0.0d0, VtAdV, N)

  DO i = 1, N
    WD(i) = VtAdV(i, i)
  END DO

  ALLOCATE(FVtAdV(N, N))
  CALL DHADAMARD('N', 'N', N, N, 1.0d0, Fmat, N, VtAdV, N, 0.0d0, FVtAdV, N)
  CALL DGEMM('N', 'N', N, N, N, 1.0d0, Z, LDZ, FVtAdV, N, 0.0d0, ZD, LDZ)

  DEALLOCATE(AD_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE DSPEV_D
