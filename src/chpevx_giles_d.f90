!  CHPEVX_D: Forward-mode differentiated CHPEVX (single precision packed Hermitian)
!
!  =====================================================================
SUBROUTINE CHPEVX_D(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, &
                    abstol, m, w, wd, z, zd, ldz, work, workd, rwork, rworkd, &
                    iwork, ifail, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, ldz, n
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

  ! Array Arguments
  COMPLEX, INTENT(INOUT) :: ap(*)
  COMPLEX, INTENT(INOUT) :: apd(*)
  REAL, INTENT(OUT) :: w(*), wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(OUT) :: zd(ldz, *)
  COMPLEX :: work(*)
  COMPLEX :: workd(*)
  REAL :: rwork(*), rworkd(*)
  INTEGER :: iwork(*), ifail(*)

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
  EXTERNAL :: CHPEVX, CGEMM, CHADAMARD, LSAME, CLACPY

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

  ! Call CHPEVX
  CALL CHPEVX(JOBZ, RANGE, UPLO, N, AP, VL, VU, IL, IU, ABSTOL, M, W, &
              Z, LDZ, WORK, RWORK, IWORK, IFAIL, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors
  ALLOCATE(V(N, M))
  CALL CLACPY('A', N, M, Z, LDZ, V, N)

  ! Build F matrix
  ALLOCATE(Fmat(M, M))
  Fmat = CZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        Fmat(i, j) = CMPLX(1.0E0 / (W(j) - W(i)), 0.0E0)
      END IF
    END DO
  END DO

  ! Compute V^H * AD_full
  ALLOCATE(VhAd(M, N))
  CALL CGEMM('C', 'N', M, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, M)

  ! Compute (V^H * AD_full) * V
  ALLOCATE(VhAdV(M, M))
  CALL CGEMM('N', 'N', M, M, N, CONE, VhAd, M, V, N, CZERO, VhAdV, M)

  ! Eigenvalue derivatives
  DO i = 1, M
    WD(i) = REAL(VhAdV(i, i))
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVhAdV(M, M))
  CALL CHADAMARD('N', 'N', M, M, CONE, Fmat, M, VhAdV, M, CZERO, FVhAdV, M)
  CALL CGEMM('N', 'N', N, M, M, CONE, V, N, FVhAdV, M, CZERO, ZD, LDZ)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VhAd, VhAdV, FVhAdV)

END SUBROUTINE CHPEVX_D








