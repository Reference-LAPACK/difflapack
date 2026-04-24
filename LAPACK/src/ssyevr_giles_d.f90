!  SSYEVR_D: Forward-mode differentiated SSYEVR (Single precision, MRRR algorithm)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric matrix using the Giles formula.
!
!  =====================================================================
SUBROUTINE SSYEVR_D(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
& abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, &
& liwork, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, liwork, lwork, n
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: isuppz(*), iwork(*)
  REAL, INTENT(INOUT) :: a(lda, *)
  REAL, INTENT(IN) :: ad(lda, *)
  REAL, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  REAL :: work(*), workd(*)

!     .. Local Scalars ..
  INTEGER :: i, j, lwmin, liwmin
  LOGICAL :: lquery

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: AD_full, Fmat
  REAL, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: SSYEVR, SGEMM, SHADAMARD, LSAME, SLACPY

!     .. Executable Statements ..

  LWMIN = MAX(1, 26 * N)
  LIWMIN = MAX(1, 10 * N)
  lquery = (LWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -22
      M = 0
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -24
      M = 0
      RETURN
    END IF
  END IF

  ! Make AD into a full symmetric matrix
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

  ! Call SSYEVR
  CALL SSYEVR(JOBZ, RANGE, UPLO, N, A, LDA, VL, VU, IL, IU, &
& ABSTOL, M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Build F matrix
  ALLOCATE(Fmat(M, M))
  Fmat = 0.0e0
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        Fmat(i, j) = 1.0e0 / (W(j) - W(i))
      END IF
    END DO
  END DO

  ! Compute V^T * AD_full
  ALLOCATE(VtAd(M, N))
  CALL SGEMM('T', 'N', M, N, N, 1.0e0, Z, LDZ, AD_full, N, 0.0e0, VtAd, M)

  ! Compute (V^T * AD_full) * V
  ALLOCATE(VtAdV(M, M))
  CALL SGEMM('N', 'N', M, M, N, 1.0e0, VtAd, M, Z, LDZ, 0.0e0, VtAdV, M)

  ! Eigenvalue derivatives
  DO i = 1, M
    WD(i) = VtAdV(i, i)
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtAdV(M, M))
  CALL SHADAMARD('N', 'N', M, M, 1.0e0, Fmat, M, VtAdV, M, 0.0e0, FVtAdV, M)
  CALL SGEMM('N', 'N', N, M, M, 1.0e0, Z, LDZ, FVtAdV, M, 0.0e0, ZD, LDZ)

  DEALLOCATE(AD_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE SSYEVR_D

