!  ZHPEV_D: Forward-mode differentiated ZHPEV (packed Hermitian)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  complex Hermitian matrix in packed storage using the Giles formula.
!
!  =====================================================================
SUBROUTINE ZHPEV_D(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, rwork, rworkd, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, n
  INTEGER, INTENT(OUT) :: info

  ! Array Arguments
  COMPLEX*16, INTENT(INOUT) :: ap(*)      ! Packed matrix (N*(N+1)/2)
  COMPLEX*16, INTENT(INOUT) :: apd(*)     ! Packed derivative
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(OUT) :: zd(ldz, *)
  COMPLEX*16 :: work(*)
  COMPLEX*16 :: workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)

  ! Local Scalars
  INTEGER :: i, j, k

  ! Local Arrays
  COMPLEX*16, DIMENSION(:,:), ALLOCATABLE :: V, AD_full, Fmat
  COMPLEX*16, DIMENSION(:,:), ALLOCATABLE :: VhAd, VhAdV, FVhAdV

  ! Parameters
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0

  ! External Subroutines
  LOGICAL :: LSAME
  EXTERNAL :: ZHPEV, ZGEMM, ZHADAMARD, LSAME, ZLACPY

  ! Unpack APD into full Hermitian matrix AD_full
  ALLOCATE(AD_full(N, N))
  k = 1
  IF (LSAME(UPLO, 'U')) THEN
    ! Upper triangle stored column by column
    DO j = 1, N
      DO i = 1, j
        AD_full(i, j) = APD(k)
        AD_full(j, i) = CONJG(APD(k))
        k = k + 1
      END DO
    END DO
  ELSE
    ! Lower triangle stored column by column
    DO j = 1, N
      DO i = j, N
        AD_full(i, j) = APD(k)
        AD_full(j, i) = CONJG(APD(k))
        k = k + 1
      END DO
    END DO
  END IF

  ! Call ZHPEV to compute eigenvalues and eigenvectors
  CALL ZHPEV(JOBZ, UPLO, N, AP, W, Z, LDZ, WORK, RWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors
  ALLOCATE(V(N, N))
  CALL ZLACPY('A', N, N, Z, LDZ, V, N)

  ! Build F matrix
  ALLOCATE(Fmat(N, N))
  Fmat = CZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = DCMPLX(DONE / (W(j) - W(i)), DZERO)
      END IF
    END DO
  END DO

  ! Compute V^H * AD_full
  ALLOCATE(VhAd(N, N))
  CALL ZGEMM('C', 'N', N, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, N)

  ! Compute (V^H * AD_full) * V
  ALLOCATE(VhAdV(N, N))
  CALL ZGEMM('N', 'N', N, N, N, CONE, VhAd, N, V, N, CZERO, VhAdV, N)

  ! Eigenvalue derivatives
  DO i = 1, N
    WD(i) = DBLE(VhAdV(i, i))
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVhAdV(N, N))
  CALL ZHADAMARD('N', 'N', N, N, CONE, Fmat, N, VhAdV, N, CZERO, FVhAdV, N)
  CALL ZGEMM('N', 'N', N, N, N, CONE, V, N, FVhAdV, N, CZERO, ZD, LDZ)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VhAd, VhAdV, FVhAdV)

END SUBROUTINE ZHPEV_D








