!  DSPEVD_D: Forward-mode differentiated DSPEVD (Symmetric Packed, Divide and Conquer)
!
!  =====================================================================
SUBROUTINE DSPEVD_D(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, &
&                   lwork, iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, lwork, liwork, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(IN) :: apd(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER :: iwork(*)

!     .. Local Scalars ..
  INTEGER :: i, j, k
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: AD_full, Fmat
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: DSPEVD, DGEMM, DHADAMARD, LSAME

!     .. Executable Statements ..

  ! Unpack APD to full symmetric derivative matrix
  ALLOCATE(AD_full(N, N))
  AD_full = 0.0_wp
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

  CALL DSPEVD(JOBZ, UPLO, N, AP, W, Z, LDZ, WORK, LWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ALLOCATE(Fmat(N, N))
  Fmat = 0.0_wp
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = 1.0_wp / (W(j) - W(i))
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(N, N))
  CALL DGEMM('T', 'N', N, N, N, 1.0_wp, Z, LDZ, AD_full, N, 0.0_wp, VtAd, N)

  ALLOCATE(VtAdV(N, N))
  CALL DGEMM('N', 'N', N, N, N, 1.0_wp, VtAd, N, Z, LDZ, 0.0_wp, VtAdV, N)

  DO i = 1, N
    WD(i) = VtAdV(i, i)
  END DO

  ALLOCATE(FVtAdV(N, N))
  CALL DHADAMARD('N', 'N', N, N, 1.0_wp, Fmat, N, VtAdV, N, 0.0_wp, FVtAdV, N)
  CALL DGEMM('N', 'N', N, N, N, 1.0_wp, Z, LDZ, FVtAdV, N, 0.0_wp, ZD, LDZ)

  DEALLOCATE(AD_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE DSPEVD_D



