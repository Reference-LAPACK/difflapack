!  CHPEVD_D: Forward-mode differentiated CHPEVD (single precision packed Hermitian, D&C)
!
!  =====================================================================
SUBROUTINE CHPEVD_D(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, &
                    work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, lwork, lrwork, liwork, n
  INTEGER, INTENT(OUT) :: info

  ! Array Arguments
  COMPLEX, INTENT(INOUT) :: ap(*)
  COMPLEX, INTENT(INOUT) :: apd(*)
  REAL, INTENT(OUT) :: w(*), wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(OUT) :: zd(ldz, *)
  COMPLEX :: work(*)
  COMPLEX :: workd(*)
  REAL :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)

  ! Local Scalars
  INTEGER :: i, j, k

  ! Local Arrays
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: V, AD_full, Fmat
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: VhAd, VhAdV, FVhAdV

  ! Parameters
  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)

  ! External Subroutines
  LOGICAL :: LSAME
  EXTERNAL :: CHPEVD, CGEMM, CHADAMARD, LSAME, CLACPY

  ! Unpack APD into full Hermitian matrix
  ALLOCATE(AD_full(N, N))
  k = 1
  IF (LSAME(UPLO, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        AD_full(i, j) = APD(k)
        AD_full(j, i) = CONJG(APD(k))
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        AD_full(i, j) = APD(k)
        AD_full(j, i) = CONJG(APD(k))
        k = k + 1
      END DO
    END DO
  END IF

  ! Call CHPEVD
  CALL CHPEVD(JOBZ, UPLO, N, AP, W, Z, LDZ, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors
  ALLOCATE(V(N, N))
  CALL CLACPY('A', N, N, Z, LDZ, V, N)

  ! Build F matrix
  ALLOCATE(Fmat(N, N))
  Fmat = CZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = CMPLX(1.0E0 / (W(j) - W(i)), 0.0E0)
      END IF
    END DO
  END DO

  ! Compute V^H * AD_full
  ALLOCATE(VhAd(N, N))
  CALL CGEMM('C', 'N', N, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, N)

  ! Compute (V^H * AD_full) * V
  ALLOCATE(VhAdV(N, N))
  CALL CGEMM('N', 'N', N, N, N, CONE, VhAd, N, V, N, CZERO, VhAdV, N)

  ! Eigenvalue derivatives
  DO i = 1, N
    WD(i) = REAL(VhAdV(i, i))
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVhAdV(N, N))
  CALL CHADAMARD('N', 'N', N, N, CONE, Fmat, N, VhAdV, N, CZERO, FVhAdV, N)
  CALL CGEMM('N', 'N', N, N, N, CONE, V, N, FVhAdV, N, CZERO, ZD, LDZ)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VhAd, VhAdV, FVhAdV)

END SUBROUTINE CHPEVD_D








