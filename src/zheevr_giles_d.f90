!  ZHEEVR_D: Forward-mode differentiated ZHEEVR (RRR algorithm)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  complex Hermitian matrix using the Giles formula.
!
!  =====================================================================
SUBROUTINE ZHEEVR_D(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
                    abstol, m, w, wd, z, zd, ldz, isuppz, &
                    work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, lwork, lrwork, liwork, n
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

  ! Array Arguments
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(INOUT) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(OUT) :: zd(ldz, *)
  INTEGER :: isuppz(*)
  COMPLEX*16 :: work(*)
  COMPLEX*16 :: workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)

  ! Local Scalars
  INTEGER :: i, j, lwmin, lrwmin, liwmin
  LOGICAL :: lquery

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
  EXTERNAL :: ZHEEVR, ZGEMM, ZHADAMARD, LSAME, ZLACPY

  LWMIN = MAX(1, 2 * N)
  LRWMIN = MAX(1, 24 * N)
  LIWMIN = MAX(1, 10 * N)
  lquery = (LWORK == -1 .OR. LRWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -22
      M = 0
      RETURN
    END IF
    IF (LRWORK < LRWMIN) THEN
      INFO = -25
      M = 0
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -27
      M = 0
      RETURN
    END IF
  END IF

  ! Make AD into a full Hermitian matrix
  ALLOCATE(AD_full(N, N))
  IF (LSAME(UPLO, 'L')) THEN
    DO j = 1, N
      DO i = j, N
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = CONJG(AD(i, j))
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = 1, j
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = CONJG(AD(i, j))
      END DO
    END DO
  END IF

  ! Call ZHEEVR to compute eigenvalues and eigenvectors
  CALL ZHEEVR(JOBZ, RANGE, UPLO, N, A, LDA, VL, VU, IL, IU, ABSTOL, M, W, &
              Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors
  ALLOCATE(V(N, M))
  CALL ZLACPY('A', N, M, Z, LDZ, V, N)

  ! Build F matrix (M x M for computed eigenvalues)
  ALLOCATE(Fmat(M, M))
  Fmat = CZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        Fmat(i, j) = DCMPLX(DONE / (W(j) - W(i)), DZERO)
      END IF
    END DO
  END DO

  ! Compute V^H * AD_full (M x N) * (N x N) -> (M x N)
  ALLOCATE(VhAd(M, N))
  CALL ZGEMM('C', 'N', M, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, M)

  ! Compute (V^H * AD_full) * V  (M x N) * (N x M) -> (M x M)
  ALLOCATE(VhAdV(M, M))
  CALL ZGEMM('N', 'N', M, M, N, CONE, VhAd, M, V, N, CZERO, VhAdV, M)

  ! Eigenvalue derivatives
  DO i = 1, M
    WD(i) = DBLE(VhAdV(i, i))
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVhAdV(M, M))
  CALL ZHADAMARD('N', 'N', M, M, CONE, Fmat, M, VhAdV, M, CZERO, FVhAdV, M)
  
  ! ZD = V * (F ⊙ VhAdV)  (N x M) * (M x M) -> (N x M)
  CALL ZGEMM('N', 'N', N, M, M, CONE, V, N, FVhAdV, M, CZERO, ZD, LDZ)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VhAd, VhAdV, FVhAdV)

END SUBROUTINE ZHEEVR_D








