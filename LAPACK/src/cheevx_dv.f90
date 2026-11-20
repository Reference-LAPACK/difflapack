!  CHEEVX_DV: vector-direction forward mode for CHEEVX (one primal CHEEVX).
!
!  =====================================================================
SUBROUTINE CHEEVX_DV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, iwork, ifail, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

  COMPLEX, INTENT(INOUT) :: a(lda, *), ad(ndir, n, lda)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, n)
  COMPLEX, INTENT(OUT) :: zd(ndir, n, ldz)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*), ifail(*)

  INTEGER :: idir
  INTEGER :: i, j, lwmin

  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: alocal, ad_full, fmat
  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: v, vhad, vhadv, fvhadv, zd_tmp

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)

  LOGICAL :: LSAME
  EXTERNAL :: CHEEVX, CGEMM, CHADAMARD, LSAME, CLACPY

  ! Derivatives require eigenvectors.
  IF (.NOT. LSAME(JOBZ, 'V')) THEN
    INFO = -1
    M = 0
    RETURN
  END IF

  IF (N <= 1) THEN
    LWMIN = 1
  ELSE
    LWMIN = 2 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -17
    M = 0
    RETURN
  END IF

  ALLOCATE(ALOCAL(N, N))
  CALL CLACPY('A', N, N, A, LDA, ALOCAL, N)
  CALL CHEEVX(JOBZ, RANGE, UPLO, N, ALOCAL, N, VL, VU, IL, IU, ABSTOL, M, W, &
       Z, LDZ, WORK, LWORK, RWORK, IWORK, IFAIL, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  IF (LWORK == -1) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF

  CALL CLACPY('A', N, N, ALOCAL, N, A, LDA)

  ALLOCATE(V(N, M))
  CALL CLACPY('A', N, M, Z, LDZ, V, N)

  ALLOCATE(Fmat(M, M))
  Fmat = CZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0E0 * EPSILON(1.0E0) * MAX(ABS(W(i)), ABS(W(j)), 1.0E0)) THEN
          Fmat(i, j) = CMPLX(1.0E0 / (W(j) - W(i)), 0.0E0)
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(VhAd(M, N), VhAdV(M, M), FVhAdV(M, M), AD_full(N, N), zd_tmp(N, M))

  DO idir = 1, ndir
    IF (LSAME(UPLO, 'L')) THEN
      DO j = 1, N
        DO i = j, N
          AD_full(i, j) = ad(idir, i, j)
          AD_full(j, i) = CONJG(ad(idir, i, j))
        END DO
      END DO
    ELSE
      DO j = 1, N
        DO i = 1, j
          AD_full(i, j) = ad(idir, i, j)
          AD_full(j, i) = CONJG(ad(idir, i, j))
        END DO
      END DO
    END IF

    CALL CGEMM('C', 'N', M, N, N, CONE, V, N, AD_full, N, CZERO, VhAd, M)
    CALL CGEMM('N', 'N', M, M, N, CONE, VhAd, M, V, N, CZERO, VhAdV, M)

    DO i = 1, M
      wd(idir, i) = REAL(VhAdV(i, i))
    END DO

    CALL CHADAMARD('N', 'N', M, M, CONE, Fmat, M, VhAdV, M, CZERO, FVhAdV, M)
    CALL CGEMM('N', 'N', N, M, M, CONE, V, N, FVhAdV, M, CZERO, zd_tmp, N)
    DO j = 1, M
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ALOCAL, V, Fmat, VhAd, VhAdV, FVhAdV, AD_full, zd_tmp)

END SUBROUTINE CHEEVX_DV
