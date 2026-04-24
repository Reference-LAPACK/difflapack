!  DSYGVX_DV: vector-direction forward mode for DSYGVX (one primal DSYGVX).
!
!  =====================================================================
SUBROUTINE DSYGVX_DV(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, &
     vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, n, il, iu, ndir
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, n), b(ldb, n)
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, n, lda), bd(ndir, n, ldb)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(5*n), ifail(n)

  INTEGER :: idir
  INTEGER :: i, j, k, lwmin
  DOUBLE PRECISION :: lambda_i, v_dA_v, v_dB_v, numer, denom, diff_mag
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  DOUBLE PRECISION, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: dA_v(:, :), dB_v(:, :), B_v(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: B_orig(:, :), vBv_vec(:), Fmat(:, :)

  DOUBLE PRECISION, PARAMETER :: dzero = 0.0d0, done = 1.0d0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0d-8, DEF_TOL = 1.0d-10
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

  EXTERNAL :: DSYGVX, DGEMM, DLACPY

  ! This implementation currently supports only ITYPE=1.
  IF (itype /= 1) THEN
    info = -1
    m = 0
    RETURN
  END IF

  ! Derivatives require eigenvectors.
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -2
    m = 0
    RETURN
  END IF

  compute_z = LSAME(jobz, 'V')
  wd = dzero
  IF (compute_z) zd = dzero

  LWMIN = MAX(1, 8 * N)
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -20
    M = 0
    RETURN
  END IF

  ALLOCATE(B_orig(n, n))
  CALL DLACPY('A', n, n, b, ldb, B_orig, n)

  ALLOCATE(alocal(lda, n), blocal(ldb, n))
  CALL DLACPY('A', n, n, a, lda, alocal, lda)
  CALL DLACPY('A', n, n, b, ldb, blocal, ldb)

  CALL DSYGVX(itype, jobz, range, uplo, n, alocal, lda, blocal, ldb, vl, vu, il, iu, &
       abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)

  IF (info /= 0) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF
  IF (LWORK == -1) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF
  IF (m <= 0) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF

  CALL DLACPY('A', n, n, alocal, lda, a, lda)
  CALL DLACPY('A', n, n, blocal, ldb, b, ldb)

  IF (.NOT. compute_z) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF

  DO i = 1, m
    DO j = i + 1, m
      diff_mag = ABS(w(i) - w(j))
      IF (diff_mag < EIG_TOL) THEN
        info = -301
        DEALLOCATE(B_orig, alocal, blocal)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(dA_v(n, m), dB_v(n, m), B_v(n, m), vBv_vec(m), Fmat(m, m))
  BLOCK
    DOUBLE PRECISION, ALLOCATABLE :: B_full(:, :)
    ALLOCATE(B_full(n, n))
    CALL DSYGVX_SYM_FROM_UPLO(n, uplo, B_orig, n, B_full, n)
    CALL DGEMM('N', 'N', n, m, n, done, B_full, n, z, ldz, dzero, B_v, n)
    DEALLOCATE(B_full)
  END BLOCK

  DO i = 1, m
    vBv_vec(i) = dzero
    DO k = 1, n
      vBv_vec(i) = vBv_vec(i) + z(k, i)*B_v(k, i)
    END DO
    IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
      info = -300
      DEALLOCATE(B_orig, alocal, blocal, dA_v, dB_v, B_v, vBv_vec, Fmat)
      RETURN
    END IF
  END DO

  Fmat = dzero
  DO i = 1, m
    DO j = 1, m
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(w(i)), ABS(w(j)), 1.0_wp)) THEN
          Fmat(i, j) = done/(w(j) - w(i))
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    BLOCK
      DOUBLE PRECISION, ALLOCATABLE :: AD_full(:, :), BD_full(:, :)
      ALLOCATE(AD_full(n, n), BD_full(n, n))
      CALL DSYGVX_SYM_FROM_UPLO(n, uplo, ad(idir, 1, 1), lda, AD_full, n)
      CALL DSYGVX_SYM_FROM_UPLO(n, uplo, bd(idir, 1, 1), ldb, BD_full, n)
      CALL DGEMM('N', 'N', n, m, n, done, AD_full, n, z, ldz, dzero, dA_v, n)
      CALL DGEMM('N', 'N', n, m, n, done, BD_full, n, z, ldz, dzero, dB_v, n)
      DEALLOCATE(AD_full, BD_full)
    END BLOCK

    DO i = 1, m
      v_dA_v = dzero
      v_dB_v = dzero
      DO k = 1, n
        v_dA_v = v_dA_v + z(k, i)*dA_v(k, i)
        v_dB_v = v_dB_v + z(k, i)*dB_v(k, i)
      END DO
      wd(idir, i) = (v_dA_v - w(i)*v_dB_v)/vBv_vec(i)
    END DO

    zd(idir, 1:n, 1:m) = dzero
    DO i = 1, m
      lambda_i = w(i)
      DO j = 1, m
        IF (i /= j) THEN
          numer = dzero
          DO k = 1, n
            numer = numer + z(k, j)*(dA_v(k, i) - lambda_i*dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer/denom
            DO k = 1, n
              zd(idir, k, i) = zd(idir, k, i) + Fmat(i, j)*numer*z(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO
  END DO

  DEALLOCATE(B_orig, alocal, blocal, dA_v, dB_v, B_v, vBv_vec, Fmat)

END SUBROUTINE DSYGVX_DV
