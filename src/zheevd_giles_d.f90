!  ZHEEVD_D: Forward-mode differentiated ZHEEVD (Divide & Conquer)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  complex Hermitian matrix using the Giles formula.
!
!  =====================================================================
SUBROUTINE ZHEEVD_D(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, &
                    rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  ! Scalar Arguments
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, lrwork, liwork, n
  INTEGER, INTENT(OUT) :: info

  ! Array Arguments
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(INOUT) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16 :: work(*)
  COMPLEX*16 :: workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)

  ! Local Scalars
  INTEGER :: i, j, lwmin, lrwmin, liwmin
  LOGICAL :: wantz, lquery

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
  EXTERNAL :: ZHEEVD, ZGEMM, ZHADAMARD, LSAME, ZLACPY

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

  ! Call ZHEEVD to compute eigenvalues and eigenvectors
  CALL ZHEEVD(JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Save eigenvectors
  ALLOCATE(V(N, N))
  CALL ZLACPY('A', N, N, A, LDA, V, N)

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
  CALL ZGEMM('N', 'N', N, N, N, CONE, V, N, FVhAdV, N, CZERO, AD, LDA)

  ! Cleanup
  DEALLOCATE(AD_full, V, Fmat, VhAd, VhAdV, FVhAdV)

END SUBROUTINE ZHEEVD_D








