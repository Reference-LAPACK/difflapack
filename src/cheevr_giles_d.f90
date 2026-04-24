!  CHEEVR_D: Forward-mode differentiated CHEEVR (single precision, RRR algorithm)
!
!  =====================================================================
SUBROUTINE CHEEVR_D(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
                    abstol, m, w, wd, z, zd, ldz, isuppz, &
                    work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, lwork, lrwork, liwork, n
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

  ! Array Arguments
  COMPLEX, INTENT(INOUT) :: a(lda, *)
  COMPLEX, INTENT(INOUT) :: ad(lda, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(OUT) :: zd(ldz, *)
  INTEGER :: isuppz(*)
  COMPLEX :: work(*)
  COMPLEX :: workd(*)
  REAL :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)

  ! Local Scalars
  INTEGER :: i, j, lwmin, lrwmin, liwmin
  LOGICAL :: lquery

  ! Local Arrays
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: V, AD_full, Fmat
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: VhAd, VhAdV, FVhAdV

  ! Parameters
  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)

  ! External Subroutines
  LOGICAL :: LSAME
  EXTERNAL :: CHEEVR, CGEMM, CHADAMARD, LSAME, CLACPY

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

  ! Call CHEEVR
  CALL CHEEVR(JOBZ, RANGE, UPLO, N, A, LDA, VL, VU, IL, IU, ABSTOL, M, W, &
              Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  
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

END SUBROUTINE CHEEVR_D








