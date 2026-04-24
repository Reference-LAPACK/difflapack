!  SSYEVD_D: Forward-mode differentiated SSYEVD (Single precision, Divide and Conquer)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric matrix using the Giles formula.
!
!  =====================================================================
SUBROUTINE SSYEVD_D(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, &
&                   iwork, liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: lda, lwork, liwork, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: a(lda, *), ad(lda, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  REAL :: work(*), workd(*)
  INTEGER :: iwork(*)

!     .. Local Scalars ..
  INTEGER :: i, j, lwmin, liwmin
  LOGICAL :: wantz, lquery

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: V, AD_full, Fmat
  REAL, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: SSYEVD, SGEMM, SHADAMARD, LSAME, SLACPY

!     .. Executable Statements ..

  IF (N < 0) THEN
    INFO = -3
    RETURN
  END IF
  WANTZ = LSAME(JOBZ, 'V')
  IF (N <= 1) THEN
    LWMIN = 1
    LIWMIN = 1
  ELSE IF (WANTZ) THEN
    LWMIN = 1 + 6 * N + 2 * N**2
    LIWMIN = 3 + 5 * N
  ELSE
    LWMIN = 2 * N + 1
    LIWMIN = 1
  END IF
  lquery = (LWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -11
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -13
      RETURN
    END IF
  END IF

  ALLOCATE(AD_full(N, N))
  IF (LSAME(UPLO, 'L')) THEN
    DO j = 1, N
      DO i = j, N
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = AD(i, j)
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = 1, j
        AD_full(i, j) = AD(i, j)
        AD_full(j, i) = AD(i, j)
      END DO
    END DO
  END IF

  CALL SSYEVD(JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ALLOCATE(V(N, N))
  CALL SLACPY('A', N, N, A, LDA, V, N)

  ALLOCATE(Fmat(N, N))
  Fmat = 0.0e0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = 1.0e0 / (W(j) - W(i))
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(N, N))
  CALL SGEMM('T', 'N', N, N, N, 1.0e0, V, N, AD_full, N, 0.0e0, VtAd, N)

  ALLOCATE(VtAdV(N, N))
  CALL SGEMM('N', 'N', N, N, N, 1.0e0, VtAd, N, V, N, 0.0e0, VtAdV, N)

  DO i = 1, N
    WD(i) = VtAdV(i, i)
  END DO

  ALLOCATE(FVtAdV(N, N))
  CALL SHADAMARD('N', 'N', N, N, 1.0e0, Fmat, N, VtAdV, N, 0.0e0, FVtAdV, N)
  CALL SGEMM('N', 'N', N, N, N, 1.0e0, V, N, FVtAdV, N, 0.0e0, AD, LDA)

  DEALLOCATE(AD_full, V, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE SSYEVD_D

