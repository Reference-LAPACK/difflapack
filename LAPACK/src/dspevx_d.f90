!  DSPEVX_D: Forward-mode differentiated DSPEVX (Single precision, Packed, Expert driver)
!
!  =====================================================================
SUBROUTINE DSPEVX_D(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, &
& abstol, m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, ldz, n
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(*), ifail(*)
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(IN) :: apd(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)

!     .. Local Scalars ..
  INTEGER :: i, j, k

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: AD_full, Fmat
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: DSPEVX, DGEMM, DHADAMARD, LSAME

!     .. Executable Statements ..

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

  CALL DSPEVX(JOBZ, RANGE, UPLO, N, AP, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ALLOCATE(Fmat(M, M))
  Fmat = 0.0d0
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        Fmat(i, j) = 1.0d0 / (W(j) - W(i))
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(M, N))
  CALL DGEMM('T', 'N', M, N, N, 1.0d0, Z, LDZ, AD_full, N, 0.0d0, VtAd, M)

  ALLOCATE(VtAdV(M, M))
  CALL DGEMM('N', 'N', M, M, N, 1.0d0, VtAd, M, Z, LDZ, 0.0d0, VtAdV, M)

  DO i = 1, M
    WD(i) = VtAdV(i, i)
  END DO

  ALLOCATE(FVtAdV(M, M))
  CALL DHADAMARD('N', 'N', M, M, 1.0d0, Fmat, M, VtAdV, M, 0.0d0, FVtAdV, M)
  CALL DGEMM('N', 'N', N, M, M, 1.0d0, Z, LDZ, FVtAdV, M, 0.0d0, ZD, LDZ)

  DEALLOCATE(AD_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE DSPEVX_D



