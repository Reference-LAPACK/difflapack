!  SSYGVX_DV: vector-direction forward mode for SSYGVX (one primal SSYGVX).
!
!  =====================================================================
SUBROUTINE SSYGVX_DV(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, &
     vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, iworkd, liwork, ifail, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, liwork, n, il, iu, ndir
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu
  REAL, INTENT(INOUT) :: a(lda, n), b(ldb, n)
  REAL, INTENT(IN) :: ad(ndir, lda, n), bd(ndir, ldb, n)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, ldz, n)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*), iworkd(MAX(1, LIWORK), ndir), ifail(n)

  INTEGER :: idir, i, j, k, lwmin
  REAL :: lambda_i, v_dA_v, v_dB_v, numer, denom, diff_mag
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  REAL, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  REAL, ALLOCATABLE :: dA_v(:, :), dB_v(:, :), B_v(:, :)
  REAL, ALLOCATABLE :: B_orig(:, :), vBv_vec(:), Fmat(:, :)
  REAL, ALLOCATABLE :: ad_tmp(:, :), bd_tmp(:, :)

  REAL, PARAMETER :: szero = 0.0e0, sone = 1.0e0
  REAL, PARAMETER :: EIG_TOL = 1.0e-5, DEF_TOL = 1.0e-6
  INTEGER, PARAMETER :: wp = KIND(1.0e0)

  EXTERNAL :: SSYGVX, SGEMM, SLACPY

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
  wd = szero
  IF (compute_z) zd = szero

  LWMIN = MAX(1, 8 * N)
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -20
    M = 0
    RETURN
  END IF

  ALLOCATE(B_orig(n, n))
  CALL SLACPY('A', n, n, b, ldb, B_orig, n)

  ALLOCATE(alocal(lda, n), blocal(ldb, n))
  CALL SLACPY('A', n, n, a, lda, alocal, lda)
  CALL SLACPY('A', n, n, b, ldb, blocal, ldb)

  CALL SSYGVX(itype, jobz, range, uplo, n, alocal, lda, blocal, ldb, vl, vu, il, iu, &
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

  CALL SLACPY('A', n, n, alocal, lda, a, lda)
  CALL SLACPY('A', n, n, blocal, ldb, b, ldb)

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
    REAL, ALLOCATABLE :: B_full(:, :)
    ALLOCATE(B_full(n, n))
    CALL SSYGVX_DV_SYM_FROM_UPLO(n, uplo, B_orig, n, B_full, n)
    CALL SGEMM('N', 'N', n, m, n, sone, B_full, n, z, ldz, szero, B_v, n)
    DEALLOCATE(B_full)
  END BLOCK

  DO i = 1, m
    vBv_vec(i) = szero
    DO k = 1, n
      vBv_vec(i) = vBv_vec(i) + z(k, i)*B_v(k, i)
    END DO
    IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
      info = -300
      DEALLOCATE(B_orig, alocal, blocal, dA_v, dB_v, B_v, vBv_vec, Fmat)
      RETURN
    END IF
  END DO

  Fmat = szero
  DO i = 1, m
    DO j = 1, m
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(w(i)), ABS(w(j)), 1.0_wp)) THEN
          Fmat(i, j) = sone/(w(j) - w(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(ad_tmp(lda, n), bd_tmp(ldb, n))
  DO idir = 1, ndir
    DO j = 1, n
      DO i = 1, lda
        ad_tmp(i, j) = ad(idir, i, j)
      END DO
      DO i = 1, ldb
        bd_tmp(i, j) = bd(idir, i, j)
      END DO
    END DO
    BLOCK
      REAL, ALLOCATABLE :: AD_full(:, :), BD_full(:, :)
      ALLOCATE(AD_full(n, n), BD_full(n, n))
      CALL SSYGVX_DV_SYM_FROM_UPLO(n, uplo, ad_tmp, lda, AD_full, n)
      CALL SSYGVX_DV_SYM_FROM_UPLO(n, uplo, bd_tmp, ldb, BD_full, n)
      CALL SGEMM('N', 'N', n, m, n, sone, AD_full, n, z, ldz, szero, dA_v, n)
      CALL SGEMM('N', 'N', n, m, n, sone, BD_full, n, z, ldz, szero, dB_v, n)
      DEALLOCATE(AD_full, BD_full)
    END BLOCK

    DO i = 1, m
      v_dA_v = szero
      v_dB_v = szero
      DO k = 1, n
        v_dA_v = v_dA_v + z(k, i)*dA_v(k, i)
        v_dB_v = v_dB_v + z(k, i)*dB_v(k, i)
      END DO
      wd(idir, i) = (v_dA_v - w(i)*v_dB_v)/vBv_vec(i)
    END DO

    DO i = 1, m
      DO k = 1, n
        zd(idir, k, i) = szero
      END DO
    END DO
    DO i = 1, m
      lambda_i = w(i)
      DO j = 1, m
        IF (i /= j) THEN
          numer = szero
          DO k = 1, n
            numer = numer + z(k, j)*(dA_v(k, i) - lambda_i*dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer/denom
            DO k = 1, n
              zd(idir, k, i) = zd(idir, k, i) + Fmat(j, i)*numer*z(k, j)
            END DO
          END IF
        END IF
      END DO
      v_dB_v = szero
      DO k = 1, n
        v_dB_v = v_dB_v + z(k, i)*dB_v(k, i)
      END DO
      numer = -v_dB_v/(2.0e0*vBv_vec(i))
      DO k = 1, n
        zd(idir, k, i) = zd(idir, k, i) + numer*z(k, i)
      END DO
    END DO
  END DO
  DEALLOCATE(ad_tmp, bd_tmp)

  DEALLOCATE(B_orig, alocal, blocal, dA_v, dB_v, B_v, vBv_vec, Fmat)

END SUBROUTINE SSYGVX_DV

SUBROUTINE SSYGVX_DV_SYM_FROM_UPLO(N, UPLO, APACK, LDAP, AFULL, LDAFULL)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: N, LDAP, LDAFULL
  CHARACTER, INTENT(IN) :: UPLO
  REAL, INTENT(IN) :: APACK(LDAP, *)
  REAL, INTENT(OUT) :: AFULL(LDAFULL, *)
  INTEGER :: I, J

  DO J = 1, N
    DO I = 1, N
      AFULL(I, J) = 0.0E0
    END DO
  END DO

  IF (UPLO == 'L' .OR. UPLO == 'l') THEN
    DO J = 1, N
      DO I = J, N
        AFULL(I, J) = APACK(I, J)
        AFULL(J, I) = APACK(I, J)
      END DO
    END DO
  ELSE
    DO J = 1, N
      DO I = 1, J
        AFULL(I, J) = APACK(I, J)
        AFULL(J, I) = APACK(I, J)
      END DO
    END DO
  END IF
END SUBROUTINE SSYGVX_DV_SYM_FROM_UPLO
