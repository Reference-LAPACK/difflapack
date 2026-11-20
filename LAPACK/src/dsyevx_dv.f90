!  DSYEVX_DV: vector-direction forward mode for DSYEVX (one primal DSYEVX).
!
!  =====================================================================
SUBROUTINE DSYEVX_DV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
     abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(5 * n), ifail(n)
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), ad(ndir, n, lda)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, lwmin
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: alocal, ad_full, fmat
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: vtad, vtadv, fvtadv, zd_tmp

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: DSYEVX, DGEMM, DHADAMARD, LSAME, DLACPY
!     .. Executable Statements ..

  ! Derivatives require eigenvectors.
  IF (.NOT. LSAME(JOBZ, 'V')) THEN
    INFO = -1
    M = 0
    RETURN
  END IF

  IF (N <= 1) THEN
    LWMIN = 1
  ELSE
    LWMIN = 8 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -17
    M = 0
    RETURN
  END IF

  ALLOCATE(ALOCAL(N, N))
  CALL DLACPY('A', N, N, A, LDA, ALOCAL, N)
  CALL DSYEVX(JOBZ, RANGE, UPLO, N, ALOCAL, N, VL, VU, IL, IU, &
       ABSTOL, M, W, Z, LDZ, WORK, LWORK, IWORK, IFAIL, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  IF (LWORK == -1) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF

  CALL DLACPY('A', N, N, ALOCAL, N, A, LDA)

  ALLOCATE(Fmat(M, M))
  Fmat = 0.0_wp
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0_wp * EPSILON(1.0_wp) * MAX(ABS(W(i)), ABS(W(j)), 1.0_wp)) THEN
          Fmat(i, j) = 1.0_wp / (W(j) - W(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(VtAd(M, N), VtAdV(M, M), FVtAdV(M, M), AD_full(N, N), zd_tmp(N, M))

  DO idir = 1, ndir
    AD_full = 0.0_wp
    IF (LSAME(UPLO, 'L')) THEN
      DO j = 1, N
        DO i = j, N
          AD_full(i, j) = ad(idir, i, j)
          AD_full(j, i) = ad(idir, i, j)
        END DO
      END DO
    ELSE
      DO j = 1, N
        DO i = 1, j
          AD_full(i, j) = ad(idir, i, j)
          AD_full(j, i) = ad(idir, i, j)
        END DO
      END DO
    END IF

    CALL DGEMM('T', 'N', M, N, N, 1.0_wp, Z, LDZ, AD_full, N, 0.0_wp, VtAd, M)
    CALL DGEMM('N', 'N', M, M, N, 1.0_wp, VtAd, M, Z, LDZ, 0.0_wp, VtAdV, M)

    DO i = 1, M
      wd(idir, i) = VtAdV(i, i)
    END DO

    CALL DHADAMARD('N', 'N', M, M, 1.0_wp, Fmat, M, VtAdV, M, 0.0_wp, FVtAdV, M)
    CALL DGEMM('N', 'N', N, M, M, 1.0_wp, Z, LDZ, FVtAdV, M, 0.0_wp, zd_tmp, N)
    DO j = 1, M
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ALOCAL, AD_full, Fmat, VtAd, VtAdV, FVtAdV, zd_tmp)

END SUBROUTINE DSYEVX_DV
