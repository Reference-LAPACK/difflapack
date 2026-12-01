!  SSYGVD_DV: vector-direction forward mode for SSYGVD (one primal SSYGVD).
!
!  =====================================================================
SUBROUTINE SSYGVD_DV(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
     work, workd, lwork, iwork, iworkd, liwork, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, lda, ldb, lwork, liwork, n, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: a(lda, n), ad(ndir, n, lda)
  REAL, INTENT(INOUT) :: b(ldb, n)
  REAL, INTENT(IN) :: bd(ndir, n, ldb)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*), iworkd(MAX(1, LIWORK), ndir)

  INTEGER :: idir, i, j, k, lwmin, liwmin
  REAL :: lambda_i, v_dA_v, v_dB_v, numer, denom, diff_mag
  LOGICAL :: compute_z, lquery
  LOGICAL, EXTERNAL :: LSAME
  REAL, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  REAL, ALLOCATABLE :: v(:, :), dA_v(:, :), dB_v(:, :), B_v(:, :)
  REAL, ALLOCATABLE :: B_orig(:, :), vBv_vec(:), Fmat(:, :)
  REAL, ALLOCATABLE :: ad_full(:, :), bd_full(:, :)

  REAL, PARAMETER :: szero = 0.0e0, sone = 1.0e0
  REAL, PARAMETER :: EIG_TOL = 1.0e-5, DEF_TOL = 1.0e-6
  INTEGER, PARAMETER :: wp = KIND(1.0e0)

  EXTERNAL :: SSYGVD, SGEMM, SLACPY

  compute_z = LSAME(jobz, 'V')

  IF (N <= 1) THEN
    LWMIN = 1
    LIWMIN = 1
  ELSE IF (compute_z) THEN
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

  ALLOCATE(B_orig(n, n))
  CALL SLACPY('A', n, n, b, ldb, B_orig, n)

  ALLOCATE(alocal(lda, n), blocal(ldb, n))
  CALL SLACPY('A', n, n, a, lda, alocal, lda)
  CALL SLACPY('A', n, n, b, ldb, blocal, ldb)

  CALL SSYGVD(itype, jobz, uplo, n, alocal, lda, blocal, ldb, w, work, lwork, iwork, liwork, info)

  IF (info /= 0) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF
  IF (lquery) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF

  CALL SLACPY('A', n, n, alocal, lda, a, lda)
  CALL SLACPY('A', n, n, blocal, ldb, b, ldb)

  IF (.NOT. compute_z) THEN
    wd = szero
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF

  ALLOCATE(v(n, n))
  CALL SLACPY('A', n, n, a, lda, v, n)

  DO i = 1, n
    DO j = i + 1, n
      diff_mag = ABS(w(i) - w(j))
      IF (diff_mag < EIG_TOL) THEN
        info = -301
        DEALLOCATE(B_orig, alocal, blocal, v)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(dA_v(n, n), dB_v(n, n), B_v(n, n), vBv_vec(n), Fmat(n, n), ad_full(n, n), bd_full(n, n))
  CALL SGEMM('N', 'N', n, n, n, sone, B_orig, n, v, n, szero, B_v, n)

  DO i = 1, n
    vBv_vec(i) = szero
    DO k = 1, n
      vBv_vec(i) = vBv_vec(i) + v(k, i)*B_v(k, i)
    END DO
    IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
      info = -300
      DEALLOCATE(B_orig, alocal, blocal, v, dA_v, dB_v, B_v, vBv_vec, Fmat)
      RETURN
    END IF
  END DO

  Fmat = szero
  DO i = 1, n
    DO j = 1, n
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(w(i)), ABS(w(j)), 1.0_wp)) THEN
          Fmat(i, j) = sone/(w(i) - w(j))
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    DO j = 1, n
      DO i = 1, n
        ad_full(i, j) = ad(idir, i, j)
      END DO
    END DO
    DO j = 1, n
      DO i = 1, n
        bd_full(i, j) = bd(idir, i, j)
      END DO
    END DO
    CALL SGEMM('N', 'N', n, n, n, sone, ad_full, n, v, n, szero, dA_v, n)
    CALL SGEMM('N', 'N', n, n, n, sone, bd_full, n, v, n, szero, dB_v, n)

    DO i = 1, n
      v_dA_v = szero
      v_dB_v = szero
      DO k = 1, n
        v_dA_v = v_dA_v + v(k, i)*dA_v(k, i)
        v_dB_v = v_dB_v + v(k, i)*dB_v(k, i)
      END DO
      wd(idir, i) = (v_dA_v - w(i)*v_dB_v)/vBv_vec(i)
    END DO

    ad(idir, 1:n, 1:n) = szero
    DO i = 1, n
      lambda_i = w(i)
      DO j = 1, n
        IF (i /= j) THEN
          numer = szero
          DO k = 1, n
            numer = numer + v(k, j)*(dA_v(k, i) - lambda_i*dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer/denom
            DO k = 1, n
              ad(idir, k, i) = ad(idir, k, i) + Fmat(i, j)*numer*v(k, j)
            END DO
          END IF
        END IF
      END DO
      v_dB_v = szero
      DO k = 1, n
        v_dB_v = v_dB_v + v(k, i)*dB_v(k, i)
      END DO
      numer = -v_dB_v / (sone + sone)
      DO k = 1, n
        ad(idir, k, i) = ad(idir, k, i) + numer*v(k, i)
      END DO
    END DO
  END DO

  DEALLOCATE(B_orig, alocal, blocal, v, dA_v, dB_v, B_v, vBv_vec, Fmat, ad_full, bd_full)

END SUBROUTINE SSYGVD_DV
