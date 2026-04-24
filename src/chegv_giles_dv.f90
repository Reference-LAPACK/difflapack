!  CHEGV_DV: vector-direction forward mode for CHEGV (one primal CHEGV).
!
!  =====================================================================
SUBROUTINE CHEGV_DV(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
     work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, lda, ldb, lwork, n, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: a(lda, n), ad(ndir, n, lda)
  COMPLEX, INTENT(INOUT) :: b(ldb, n)
  COMPLEX, INTENT(IN) :: bd(ndir, n, ldb)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(3*n - 2), rworkd(ndir, 3*n - 2)

  INTEGER :: idir, i, j, k, lwmin
  REAL :: lambda_i, denom
  COMPLEX :: v_dA_v, v_dB_v, numer_cmplx, numer
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  COMPLEX, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  COMPLEX, ALLOCATABLE :: v(:, :), dA_v(:, :), dB_v(:, :), B_v(:, :)
  COMPLEX, ALLOCATABLE :: B_orig(:, :), Fmat(:, :)
  REAL, ALLOCATABLE :: vBv_vec(:)

  COMPLEX, PARAMETER :: czero = (0.0e0, 0.0e0), cone = (1.0e0, 0.0e0)
  REAL, PARAMETER :: szero = 0.0e0, sone = 1.0e0
  REAL, PARAMETER :: EIG_TOL = 1.0e-5, DEF_TOL = 1.0e-6
  INTEGER, PARAMETER :: wp = KIND(1.0e0)

  EXTERNAL :: CHEGV, CGEMM, CLACPY

  compute_z = LSAME(jobz, 'V')

  LWMIN = MAX(1, 2 * N - 1)
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -11
    RETURN
  END IF

  ALLOCATE(B_orig(n, n))
  CALL CLACPY('A', n, n, b, ldb, B_orig, n)

  ALLOCATE(alocal(lda, n), blocal(ldb, n))
  CALL CLACPY('A', n, n, a, lda, alocal, lda)
  CALL CLACPY('A', n, n, b, ldb, blocal, ldb)

  CALL CHEGV(itype, jobz, uplo, n, alocal, lda, blocal, ldb, w, work, lwork, rwork, info)

  IF (info /= 0) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF
  IF (LWORK == -1) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF

  CALL CLACPY('A', n, n, alocal, lda, a, lda)
  CALL CLACPY('A', n, n, blocal, ldb, b, ldb)

  IF (.NOT. compute_z) THEN
    wd = szero
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF

  ALLOCATE(v(n, n))
  CALL CLACPY('A', n, n, a, lda, v, n)

  DO i = 1, n
    DO j = i + 1, n
      IF (ABS(w(i) - w(j)) < EIG_TOL) THEN
        info = -301
        DEALLOCATE(B_orig, alocal, blocal, v)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(dA_v(n, n), dB_v(n, n), B_v(n, n), vBv_vec(n), Fmat(n, n))
  CALL CGEMM('N', 'N', n, n, n, cone, B_orig, n, v, n, czero, B_v, n)

  DO i = 1, n
    vBv_vec(i) = szero
    DO k = 1, n
      vBv_vec(i) = vBv_vec(i) + REAL(CONJG(v(k, i))*B_v(k, i))
    END DO
    IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
      info = -300
      DEALLOCATE(B_orig, alocal, blocal, v, dA_v, dB_v, B_v, vBv_vec, Fmat)
      RETURN
    END IF
  END DO

  Fmat = czero
  DO i = 1, n
    DO j = 1, n
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(w(i)), ABS(w(j)), 1.0_wp)) THEN
          Fmat(i, j) = CMPLX(sone/(w(j) - w(i)), 0.0e0)
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    CALL CGEMM('N', 'N', n, n, n, cone, ad(idir, 1, 1), lda, v, n, czero, dA_v, n)
    CALL CGEMM('N', 'N', n, n, n, cone, bd(idir, 1, 1), ldb, v, n, czero, dB_v, n)

    DO i = 1, n
      v_dA_v = czero
      v_dB_v = czero
      DO k = 1, n
        v_dA_v = v_dA_v + CONJG(v(k, i))*dA_v(k, i)
        v_dB_v = v_dB_v + CONJG(v(k, i))*dB_v(k, i)
      END DO
      numer_cmplx = v_dA_v - CMPLX(w(i), 0.0e0)*v_dB_v
      wd(idir, i) = REAL(numer_cmplx)/vBv_vec(i)
    END DO

    ad(idir, 1:n, 1:n) = czero
    DO i = 1, n
      lambda_i = w(i)
      DO j = 1, n
        IF (i /= j) THEN
          numer = czero
          DO k = 1, n
            numer = numer + CONJG(v(k, j))*(dA_v(k, i) - CMPLX(lambda_i, 0.0e0)*dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer/CMPLX(denom, 0.0e0)
            DO k = 1, n
              ad(idir, k, i) = ad(idir, k, i) + Fmat(i, j)*numer*v(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO
  END DO

  DEALLOCATE(B_orig, alocal, blocal, v, dA_v, dB_v, B_v, vBv_vec, Fmat)

END SUBROUTINE CHEGV_DV
