!  ZHPEVX_D: Forward-mode differentiated ZHPEVX (packed Hermitian, Bisection)
!
!  =====================================================================
SUBROUTINE ZHPEVX_D(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, &
                    abstol, m, w, wd, z, zd, ldz, work, workd, rwork, rworkd, &
                    iwork, ifail, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, ldz, n
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

  ! Array Arguments
  COMPLEX*16, INTENT(INOUT) :: ap(*)
  COMPLEX*16, INTENT(INOUT) :: apd(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(OUT) :: zd(ldz, *)
  COMPLEX*16 :: work(*)
  COMPLEX*16 :: workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  INTEGER :: iwork(*), ifail(*)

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
  EXTERNAL :: ZHPEVX, ZGEMM, ZHADAMARD, LSAME, ZLACPY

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

  ! Call ZHPEVX
  CALL ZHPEVX(JOBZ, RANGE, UPLO, N, AP, VL, VU, IL, IU, ABSTOL, M, W, &
              Z, LDZ, WORK, RWORK, IWORK, IFAIL, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors
  ALLOCATE(V(N, M))
  CALL ZLACPY('A', N, M, Z, LDZ, V, N)

  ! Build F matrix
  ALLOCATE(Fmat(M, M))
  Fmat = CZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        Fmat(i, j) = DCMPLX(DONE / (W(j) - W(i)), DZERO)
      END IF
    END DO
  END DO

  ! Compute V^H * AD_full
  ALLOCATE(VhAd(M, N))
  CALL ZGEMM('C', 'N', M, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, M)

  ! Compute (V^H * AD_full) * V
  ALLOCATE(VhAdV(M, M))
  CALL ZGEMM('N', 'N', M, M, N, CONE, VhAd, M, V, N, CZERO, VhAdV, M)

  ! Eigenvalue derivatives
  DO i = 1, M
    WD(i) = DBLE(VhAdV(i, i))
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVhAdV(M, M))
  CALL ZHADAMARD('N', 'N', M, M, CONE, Fmat, M, VhAdV, M, CZERO, FVhAdV, M)
  CALL ZGEMM('N', 'N', N, M, M, CONE, V, N, FVhAdV, M, CZERO, ZD, LDZ)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VhAd, VhAdV, FVhAdV)

END SUBROUTINE ZHPEVX_D








