!  DSYEVR_DV: vector-direction forward mode for DSYEVR (one primal DSYEVR).
!  Dense scratch: stack when element count <= STACK_MAX_ELEM, else heap (DSYSVX_DV pattern).
!
!  =====================================================================
SUBROUTINE DSYEVR_DV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
     abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, &
     liwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, lda, ldz, liwork, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: isuppz(*), iwork(*)
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, *), zd(ndir, ldz, n)
  DOUBLE PRECISION :: work(*), workd(ndir, MAX(1, LWORK))

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, lwmin, liwmin, mz, mloc
  LOGICAL :: lquery
  LOGICAL :: heap_alocal, heap_tan
  INTEGER(KIND=8), PARAMETER :: STACK_MAX_ELEM = 1048576_8
  INTEGER(KIND=8) :: ne_a, ne_tan
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays (heap path) ..
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: alocal_h
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: fmat_h, ad_full_h
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: vtad_h, vtadv_h, fvtadv_h
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: zd_tmp_h

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: DSYEVR, DGEMM, DLACPY, DHADAMARD, LSAME
!     .. Executable Statements ..

  IF (.NOT. LSAME(JOBZ, 'V')) THEN
    INFO = -1
    M = 0
    RETURN
  END IF

  LWMIN = MAX(1, 26 * N)
  LIWMIN = MAX(1, 10 * N)
  lquery = (LWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -18
      M = 0
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -20
      M = 0
      RETURN
    END IF
  END IF

  ne_a = INT(N, KIND=8) * INT(N, KIND=8)
  heap_alocal = ne_a > STACK_MAX_ELEM

  IF (heap_alocal) THEN
    ALLOCATE(ALOCAL_H(N, N))
    CALL dense_sym_primal(ALOCAL_H)
    IF (INFO /= 0) THEN
      DEALLOCATE(ALOCAL_H)
      RETURN
    END IF
    IF (lquery) THEN
      DEALLOCATE(ALOCAL_H)
      RETURN
    END IF
    CALL DLACPY('A', N, N, ALOCAL_H, N, A, LDA)
    DEALLOCATE(ALOCAL_H)
  ELSE
    BLOCK
      DOUBLE PRECISION :: alocal(N, N)
      CALL dense_sym_primal(ALOCAL)
      IF (INFO /= 0) RETURN
      IF (lquery) RETURN
      CALL DLACPY('A', N, N, ALOCAL, N, A, LDA)
    END BLOCK
  END IF

  mloc = M
  mz = MAX(1, mloc)
  ne_tan = INT(mloc, KIND=8) * INT(mloc, KIND=8) &
      + INT(mloc, KIND=8) * INT(N, KIND=8) &
      + INT(mloc, KIND=8) * INT(mloc, KIND=8) &
      + INT(mloc, KIND=8) * INT(mloc, KIND=8) &
      + INT(N, KIND=8) * INT(N, KIND=8) &
      + INT(LDZ, KIND=8) * INT(MZ, KIND=8)
  heap_tan = ne_tan > STACK_MAX_ELEM

  IF (heap_tan) THEN
    ALLOCATE(FMAT_H(mloc, mloc), VTAD_H(mloc, N), VTADV_H(mloc, mloc), FVTADV_H(mloc, mloc), AD_FULL_H(N, N))
    ALLOCATE(ZD_TMP_H(LDZ, MZ))
    CALL tangent_loop(FMAT_H, VTAD_H, VTADV_H, FVTADV_H, AD_FULL_H, ZD_TMP_H)
    DEALLOCATE(FMAT_H, VTAD_H, VTADV_H, FVTADV_H, AD_FULL_H, ZD_TMP_H)
  ELSE
    BLOCK
      DOUBLE PRECISION :: fmat(mloc, mloc), vtad(mloc, N), vtadv(mloc, mloc), fvtadv(mloc, mloc), ad_full(N, N)
      DOUBLE PRECISION :: zd_tmp(ldz, mz)
      CALL tangent_loop(FMAT, VTAD, VTADV, FVTADV, AD_FULL, ZD_TMP)
    END BLOCK
  END IF

CONTAINS

  SUBROUTINE dense_sym_primal(aloc)
    DOUBLE PRECISION, INTENT(INOUT) :: aloc(N, N)
    CALL DLACPY('A', N, N, A, LDA, aloc, N)
    IF (LSAME(UPLO, 'L')) THEN
      DO j = 1, N
        DO i = j + 1, N
          aloc(j, i) = aloc(i, j)
        END DO
      END DO
    ELSE
      DO j = 1, N
        DO i = 1, j - 1
          aloc(j, i) = aloc(i, j)
        END DO
      END DO
    END IF
    CALL DSYEVR(JOBZ, RANGE, UPLO, N, aloc, N, VL, VU, IL, IU, &
         ABSTOL, M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  END SUBROUTINE dense_sym_primal

  SUBROUTINE tangent_loop(fmat, vtad, vtadv, fvtadv, ad_full, zd_tmp)
    DOUBLE PRECISION, INTENT(INOUT) :: fmat(:, :), vtad(:, :), vtadv(:, :), fvtadv(:, :), ad_full(:, :), zd_tmp(:, :)

    fmat = 0.0_wp
    DO i = 1, mloc
      DO j = 1, mloc
        IF (i /= j) THEN
          IF (ABS(W(j) - W(i)) > 1.0_wp * EPSILON(1.0_wp) * MAX(ABS(W(i)), ABS(W(j)), 1.0_wp)) THEN
            fmat(i, j) = 1.0_wp / (W(j) - W(i))
          END IF
        END IF
      END DO
    END DO

    DO idir = 1, ndir
      ad_full = 0.0_wp
      IF (LSAME(UPLO, 'L')) THEN
        DO j = 1, N
          DO i = j, N
            ad_full(i, j) = ad(idir, i, j)
            ad_full(j, i) = ad(idir, i, j)
          END DO
        END DO
      ELSE
        DO j = 1, N
          DO i = 1, j
            ad_full(i, j) = ad(idir, i, j)
            ad_full(j, i) = ad(idir, i, j)
          END DO
        END DO
      END IF

      CALL DGEMM('T', 'N', mloc, N, N, 1.0_wp, Z, LDZ, ad_full, N, 0.0_wp, vtad, mloc)
      CALL DGEMM('N', 'N', mloc, mloc, N, 1.0_wp, vtad, mloc, Z, LDZ, 0.0_wp, vtadv, mloc)

      DO i = 1, mloc
        wd(idir, i) = vtadv(i, i)
      END DO

      CALL DHADAMARD('N', 'N', mloc, mloc, 1.0_wp, fmat, mloc, vtadv, mloc, 0.0_wp, fvtadv, mloc)
      zd_tmp = 0.0_wp
      CALL DGEMM('N', 'N', N, mloc, mloc, 1.0_wp, Z, LDZ, fvtadv, mloc, 0.0_wp, zd_tmp, LDZ)
      DO j = 1, mloc
        DO i = 1, N
          zd(idir, i, j) = zd_tmp(i, j)
        END DO
      END DO
    END DO
  END SUBROUTINE tangent_loop

END SUBROUTINE DSYEVR_DV
