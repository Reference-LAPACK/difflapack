!  CHEGVX_DV: vector-direction forward mode for CHEGVX (one primal CHEGVX).
!
!  =====================================================================
SUBROUTINE CHEGVX_DV(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, &
     vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, ifail, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, lrwork, n, il, iu, ndir
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu
  COMPLEX, INTENT(INOUT) :: a(lda, n), b(ldb, n)
  COMPLEX, INTENT(IN) :: ad(ndir, n, lda), bd(ndir, n, ldb)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(MAX(1, LRWORK), ndir)
  INTEGER :: iwork(5*n), ifail(n)

  INTEGER :: idir
  INTEGER :: i, j, k, lwmin
  REAL :: lambda_i, diff_mag, denom
  COMPLEX :: v_dA_v, v_dB_v, numer_cmplx, numer
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  COMPLEX, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  COMPLEX, ALLOCATABLE :: dA_v(:, :), dB_v(:, :), B_v(:, :)
  COMPLEX, ALLOCATABLE :: B_orig(:, :), Fmat(:, :)
  REAL, ALLOCATABLE :: vBv_vec(:)

  COMPLEX, PARAMETER :: czero = (0.0e0, 0.0e0), cone = (1.0e0, 0.0e0)
  REAL, PARAMETER :: szero = 0.0e0, sone = 1.0e0
  REAL, PARAMETER :: EIG_TOL = 1.0e-5, DEF_TOL = 1.0e-6
  INTEGER, PARAMETER :: wp = KIND(1.0e0)

  EXTERNAL :: CHEGVX, CGEMM, CLACPY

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

  LWMIN = MAX(1, 2 * N)
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -20
    M = 0
    RETURN
  END IF

  compute_z = LSAME(jobz, 'V')
  wd = szero
  IF (compute_z) zd = czero

  ALLOCATE(B_orig(n, n))
  CALL CLACPY('A', n, n, b, ldb, B_orig, n)

  ALLOCATE(alocal(lda, n), blocal(ldb, n))
  CALL CLACPY('A', n, n, a, lda, alocal, lda)
  CALL CLACPY('A', n, n, b, ldb, blocal, ldb)

  CALL CHEGVX(itype, jobz, range, uplo, n, alocal, lda, blocal, ldb, &
       vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, rwork, iwork, ifail, info)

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

  CALL CLACPY('A', n, n, alocal, lda, a, lda)
  CALL CLACPY('A', n, n, blocal, ldb, b, ldb)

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
    COMPLEX, ALLOCATABLE :: B_full(:, :)
    ALLOCATE(B_full(n, n))
    CALL CHEGVX_DV_HERM_FROM_UPLO(n, uplo, B_orig, n, B_full, n)
    CALL CGEMM('N', 'N', n, m, n, cone, B_full, n, z, ldz, czero, B_v, n)
    DEALLOCATE(B_full)
  END BLOCK

  DO i = 1, m
    vBv_vec(i) = szero
    DO k = 1, n
      vBv_vec(i) = vBv_vec(i) + REAL(CONJG(z(k, i))*B_v(k, i))
    END DO
    IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
      info = -300
      DEALLOCATE(B_orig, alocal, blocal, dA_v, dB_v, B_v, vBv_vec, Fmat)
      RETURN
    END IF
  END DO

  Fmat = czero
  DO i = 1, m
    DO j = 1, m
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(w(i)), ABS(w(j)), 1.0_wp)) THEN
          Fmat(i, j) = CMPLX(sone/(w(j) - w(i)), 0.0e0)
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    BLOCK
      COMPLEX, ALLOCATABLE :: AD_full(:, :), BD_full(:, :)
      ALLOCATE(AD_full(n, n), BD_full(n, n))
      CALL CHEGVX_DV_HERM_FROM_UPLO(n, uplo, ad(idir, 1, 1), lda, AD_full, n)
      CALL CHEGVX_DV_HERM_FROM_UPLO(n, uplo, bd(idir, 1, 1), ldb, BD_full, n)
      CALL CGEMM('N', 'N', n, m, n, cone, AD_full, n, z, ldz, czero, dA_v, n)
      CALL CGEMM('N', 'N', n, m, n, cone, BD_full, n, z, ldz, czero, dB_v, n)
      DEALLOCATE(AD_full, BD_full)
    END BLOCK

    DO i = 1, m
      v_dA_v = czero
      v_dB_v = czero
      DO k = 1, n
        v_dA_v = v_dA_v + CONJG(z(k, i))*dA_v(k, i)
        v_dB_v = v_dB_v + CONJG(z(k, i))*dB_v(k, i)
      END DO
      numer_cmplx = v_dA_v - CMPLX(w(i), 0.0e0)*v_dB_v
      wd(idir, i) = REAL(numer_cmplx)/vBv_vec(i)
    END DO

    zd(idir, 1:n, 1:m) = czero
    DO i = 1, m
      lambda_i = w(i)
      DO j = 1, m
        IF (i /= j) THEN
          numer = czero
          DO k = 1, n
            numer = numer + CONJG(z(k, j))*(dA_v(k, i) - CMPLX(lambda_i, 0.0e0)*dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer/CMPLX(denom, 0.0e0)
            DO k = 1, n
              zd(idir, k, i) = zd(idir, k, i) + Fmat(i, j)*numer*z(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO
  END DO

  DEALLOCATE(B_orig, alocal, blocal, dA_v, dB_v, B_v, vBv_vec, Fmat)

END SUBROUTINE CHEGVX_DV

SUBROUTINE CHEGVX_DV_HERM_FROM_UPLO(N, UPLO, APACK, LDAP, AFULL, LDAFULL)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: N, LDAP, LDAFULL
  CHARACTER, INTENT(IN) :: UPLO
  COMPLEX, INTENT(IN) :: APACK(LDAP, *)
  COMPLEX, INTENT(OUT) :: AFULL(LDAFULL, *)
  INTEGER :: I, J

  DO J = 1, N
    DO I = 1, N
      AFULL(I, J) = (0.0E0, 0.0E0)
    END DO
  END DO

  IF (UPLO == 'L' .OR. UPLO == 'l') THEN
    DO J = 1, N
      DO I = J, N
        AFULL(I, J) = APACK(I, J)
        AFULL(J, I) = CONJG(APACK(I, J))
      END DO
    END DO
  ELSE
    DO J = 1, N
      DO I = 1, J
        AFULL(I, J) = APACK(I, J)
        AFULL(J, I) = CONJG(APACK(I, J))
      END DO
    END DO
  END IF
END SUBROUTINE CHEGVX_DV_HERM_FROM_UPLO
