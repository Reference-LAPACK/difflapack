!  CHEEVD_D: Forward-mode differentiated CHEEVD (single precision, Divide & Conquer)
!
!  =====================================================================
SUBROUTINE CHEEVD_D(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, &
                    rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, lrwork, liwork, n
  INTEGER, INTENT(OUT) :: info

  ! Array Arguments
  COMPLEX, INTENT(INOUT) :: a(lda, *)
  COMPLEX, INTENT(INOUT) :: ad(lda, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  COMPLEX :: work(*)
  COMPLEX :: workd(*)
  REAL :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)

  ! Local Scalars
  INTEGER :: i, j, lwmin, lrwmin, liwmin
  LOGICAL :: wantz, lquery

  ! Local Arrays
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: V, AD_full, Fmat
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: VhAd, VhAdV, FVhAdV

  ! Parameters
  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)

  ! External Subroutines
  LOGICAL :: LSAME
  EXTERNAL :: CHEEVD, CGEMM, CHADAMARD, LSAME, CLACPY

  IF (N < 0) THEN
    INFO = -3
    RETURN
  END IF
  WANTZ = LSAME(JOBZ, 'V')
  IF (N <= 1) THEN
    LWMIN = 1
    LRWMIN = 1
    LIWMIN = 1
  ELSE IF (WANTZ) THEN
    LWMIN = 2 * N + N**2
    LRWMIN = 1 + 5 * N + 2 * N**2
    LIWMIN = 3 + 5 * N
  ELSE
    LWMIN = N + 1
    LRWMIN = N
    LIWMIN = 1
  END IF
  lquery = (LWORK == -1 .OR. LRWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -11
      RETURN
    END IF
    IF (LRWORK < LRWMIN) THEN
      INFO = -14
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -16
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

  ! Call CHEEVD
  CALL CHEEVD(JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors
  ALLOCATE(V(N, N))
  CALL CLACPY('A', N, N, A, LDA, V, N)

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
  CALL CGEMM('N', 'N', N, N, N, CONE, V, N, FVhAdV, N, CZERO, AD, LDA)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VhAd, VhAdV, FVhAdV)

END SUBROUTINE CHEEVD_D








