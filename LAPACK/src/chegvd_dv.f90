!  CHEGVD_DV: vector-direction forward mode for CHEGVD (one primal CHEGVD).
!
!  =====================================================================
SUBROUTINE CHEGVD_DV(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
     work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, lda, ldb, lwork, lrwork, liwork, n, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: a(lda, n)
  COMPLEX, INTENT(INOUT) :: ad(ndir, n, lda)
  COMPLEX, INTENT(INOUT) :: b(ldb, n)
  COMPLEX, INTENT(IN) :: bd(ndir, n, ldb)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)

  INTEGER :: idir
  INTEGER :: i, j, k, lwmin, lrwmin, liwmin
  REAL :: lambda_i, v_dA_v, v_dB_v, denom, diff_mag
  COMPLEX :: numer_cmplx
  LOGICAL :: compute_z, lquery
  LOGICAL, EXTERNAL :: LSAME
  COMPLEX, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  COMPLEX, ALLOCATABLE :: v(:, :), dA_v(:, :), dB_v(:, :), B_v(:, :)
  COMPLEX, ALLOCATABLE :: B_orig(:, :), ad_tmp(:, :), bd_tmp(:, :)
  REAL, ALLOCATABLE :: vBv_vec(:), Fmat(:, :)

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0), CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: DZERO = 0.0E0, DONE = 1.0E0
  REAL, PARAMETER :: EIG_TOL = 1.0E-4, DEF_TOL = 1.0E-5

  EXTERNAL :: CHEGVD, CGEMM, CLACPY

  compute_z = LSAME(jobz, 'V')

  IF (N <= 1) THEN
    LWMIN = 1
    LRWMIN = 1
    LIWMIN = 1
  ELSE IF (compute_z) THEN
    LWMIN = 2 * N + N**2
    LRWMIN = 1 + 5 * N + 2 * N**2
    LIWMIN = 3 + 5 * N
  ELSE
    LWMIN = N + 1
    LRWMIN = N
    LIWMIN = 1
  END IF
  lquery = (LWORK == -1 .OR. LIWORK == -1 .OR. LRWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -11
      RETURN
    END IF
    IF (LRWORK < LRWMIN) THEN
      INFO = -13
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -15
      RETURN
    END IF
  END IF

  ALLOCATE(B_orig(n, n))
  CALL CLACPY('A', n, n, b, ldb, B_orig, n)

  ALLOCATE(alocal(lda, n), blocal(ldb, n))
  CALL CLACPY('A', n, n, a, lda, alocal, lda)
  CALL CLACPY('A', n, n, b, ldb, blocal, ldb)

  CALL CHEGVD(itype, jobz, uplo, n, alocal, lda, blocal, ldb, w, work, lwork, &
               rwork, lrwork, iwork, liwork, info)

  IF (info /= 0) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF
  IF (lquery) THEN
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF

  CALL CLACPY('A', n, n, alocal, lda, a, lda)
  CALL CLACPY('A', n, n, blocal, ldb, b, ldb)

  IF (.NOT. compute_z) THEN
    wd = DZERO
    DEALLOCATE(B_orig, alocal, blocal)
    RETURN
  END IF

  ALLOCATE(v(n, n))
  CALL CLACPY('A', n, n, a, lda, v, n)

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

  ALLOCATE(dA_v(n, n), dB_v(n, n), B_v(n, n), vBv_vec(n), Fmat(n, n))
  ALLOCATE(ad_tmp(n, n), bd_tmp(n, n))
  CALL CGEMM('N', 'N', n, n, n, CONE, B_orig, n, v, n, CZERO, B_v, n)

  DO i = 1, n
    vBv_vec(i) = DZERO
    DO k = 1, n
      vBv_vec(i) = vBv_vec(i) + REAL(CONJG(v(k, i)) * B_v(k, i))
    END DO
    IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
      info = -300
      DEALLOCATE(B_orig, alocal, blocal, v, dA_v, dB_v, B_v, vBv_vec, Fmat, ad_tmp, bd_tmp)
      RETURN
    END IF
  END DO

  Fmat = DZERO
  DO i = 1, n
    DO j = 1, n
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > EPSILON(1.0E0) * MAX(ABS(w(i)), ABS(w(j)), 1.0E0)) THEN
          Fmat(i, j) = DONE / (w(j) - w(i))
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    DO j = 1, n
      DO i = 1, n
        ad_tmp(i, j) = ad(idir, i, j)
        bd_tmp(i, j) = bd(idir, i, j)
      END DO
    END DO

    CALL CGEMM('N', 'N', n, n, n, CONE, ad_tmp, n, v, n, CZERO, dA_v, n)
    CALL CGEMM('N', 'N', n, n, n, CONE, bd_tmp, n, v, n, CZERO, dB_v, n)

    DO i = 1, n
      v_dA_v = DZERO
      v_dB_v = DZERO
      DO k = 1, n
        v_dA_v = v_dA_v + REAL(CONJG(v(k, i)) * dA_v(k, i))
        v_dB_v = v_dB_v + REAL(CONJG(v(k, i)) * dB_v(k, i))
      END DO
      wd(idir, i) = (v_dA_v - w(i) * v_dB_v) / vBv_vec(i)
    END DO

    DO j = 1, n
      DO i = 1, n
        ad_tmp(i, j) = CZERO
      END DO
    END DO
    DO i = 1, n
      lambda_i = w(i)
      DO j = 1, n
        IF (i /= j) THEN
          numer_cmplx = CZERO
          DO k = 1, n
            numer_cmplx = numer_cmplx + CONJG(v(k, j)) * (dA_v(k, i) - lambda_i * dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer_cmplx = numer_cmplx / denom
            DO k = 1, n
              ad_tmp(k, i) = ad_tmp(k, i) + Fmat(i, j) * numer_cmplx * v(k, j)
            END DO
          END IF
        END IF
      END DO
      v_dB_v = DZERO
      DO k = 1, n
        v_dB_v = v_dB_v + REAL(CONJG(v(k, i)) * dB_v(k, i))
      END DO
      DO k = 1, n
        ad_tmp(k, i) = ad_tmp(k, i) - 0.5E0 * CMPLX(v_dB_v / vBv_vec(i), DZERO) * v(k, i)
      END DO
    END DO

    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = ad_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(B_orig, alocal, blocal, v, dA_v, dB_v, B_v, vBv_vec, Fmat, ad_tmp, bd_tmp)

END SUBROUTINE CHEGVD_DV
