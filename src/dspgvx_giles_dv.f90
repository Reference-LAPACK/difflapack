!  DSPGVX_DV: vector-direction forward mode for DSPGVX (one primal DSPGVX).
!
!  =====================================================================
SUBROUTINE DSPGVX_DV(itype, jobz, range, uplo, n, ap, apd, bp, bpd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
     work, workd, lwork, ifail, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldz, lwork, n, il, iu, ndir
  INTEGER, INTENT(OUT) :: m
  CHARACTER, INTENT(IN) :: range
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(IN) :: apd(ndir, n*(n+1)/2)
  DOUBLE PRECISION, INTENT(INOUT) :: bp(*)
  DOUBLE PRECISION, INTENT(IN) :: bpd(ndir, n*(n+1)/2)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, n), zd(ndir, ldz, n)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER, INTENT(OUT) :: ifail(*)

  INTEGER :: iwork_dummy(5*n)
  INTEGER :: idir, i, j, k, npack, kk, irow
  DOUBLE PRECISION :: lambda_i, v_dA_v, v_dB_v, numer, denom
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: DSPGVX, DGEMM, DLACPY

  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0, DONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8, DEF_TOL = 1.0D-10
  INTEGER, PARAMETER :: wp = KIND(1.0D0)

  DOUBLE PRECISION, ALLOCATABLE :: ap_local(:), bp_local(:)
  DOUBLE PRECISION, ALLOCATABLE :: B_orig(:, :), ad_full(:, :), bd_full(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: dA_v(:, :), dB_v(:, :), B_v(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:), Fmat(:, :)

  compute_z = LSAME(jobz, 'V')
  wd = DZERO
  IF (compute_z) zd = DZERO
  npack = n*(n+1)/2

  ALLOCATE(ap_local(npack), bp_local(npack))
  DO i = 1, npack
    ap_local(i) = ap(i)
    bp_local(i) = bp(i)
  END DO

  ALLOCATE(B_orig(n, n))
  kk = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, n
      DO irow = 1, j
        B_orig(irow, j) = bp_local(kk)
        B_orig(j, irow) = B_orig(irow, j)
        kk = kk + 1
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO irow = j, n
        B_orig(irow, j) = bp_local(kk)
        B_orig(j, irow) = B_orig(irow, j)
        kk = kk + 1
      END DO
    END DO
  END IF

  CALL DSPGVX(itype, jobz, range, uplo, n, ap_local, bp_local, vl, vu, il, iu, abstol, m, w, z, ldz, work, &
       iwork_dummy, ifail, info)

  DO i = 1, npack
    ap(i) = ap_local(i)
    bp(i) = bp_local(i)
  END DO
  DEALLOCATE(ap_local, bp_local)

  IF (info /= 0 .OR. m <= 0) THEN
    DEALLOCATE(B_orig)
    RETURN
  END IF

  IF (.NOT. compute_z) THEN
    DEALLOCATE(B_orig)
    RETURN
  END IF

  DO i = 1, m
    DO j = i + 1, m
      IF (ABS(w(i) - w(j)) < EIG_TOL) THEN
        info = -301
        DEALLOCATE(B_orig)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(ad_full(n, n), bd_full(n, n), dA_v(n, m), dB_v(n, m), B_v(n, m), vBv_vec(m), Fmat(m, m))
  CALL DGEMM('N', 'N', n, m, n, DONE, B_orig, n, z, ldz, DZERO, B_v, n)

  DO i = 1, m
    vBv_vec(i) = DZERO
    DO k = 1, n
      vBv_vec(i) = vBv_vec(i) + z(k, i)*B_v(k, i)
    END DO
    IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
      info = -300
      DEALLOCATE(B_orig, ad_full, bd_full, dA_v, dB_v, B_v, vBv_vec, Fmat)
      RETURN
    END IF
  END DO

  Fmat = DZERO
  DO i = 1, m
    DO j = 1, m
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(w(i)), ABS(w(j)), 1.0_wp)) THEN
          Fmat(i, j) = DONE/(w(j) - w(i))
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    kk = 1
    IF (LSAME(uplo, 'U')) THEN
      DO j = 1, n
        DO irow = 1, j
          ad_full(irow, j) = apd(idir, kk)
          ad_full(j, irow) = ad_full(irow, j)
          bd_full(irow, j) = bpd(idir, kk)
          bd_full(j, irow) = bd_full(irow, j)
          kk = kk + 1
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO irow = j, n
          ad_full(irow, j) = apd(idir, kk)
          ad_full(j, irow) = ad_full(irow, j)
          bd_full(irow, j) = bpd(idir, kk)
          bd_full(j, irow) = bd_full(irow, j)
          kk = kk + 1
        END DO
      END DO
    END IF

    CALL DGEMM('N', 'N', n, m, n, DONE, ad_full, n, z, ldz, DZERO, dA_v, n)
    CALL DGEMM('N', 'N', n, m, n, DONE, bd_full, n, z, ldz, DZERO, dB_v, n)

    DO i = 1, m
      v_dA_v = DZERO
      v_dB_v = DZERO
      DO k = 1, n
        v_dA_v = v_dA_v + z(k, i)*dA_v(k, i)
        v_dB_v = v_dB_v + z(k, i)*dB_v(k, i)
      END DO
      wd(idir, i) = (v_dA_v - w(i)*v_dB_v)/vBv_vec(i)
    END DO

    zd(idir, 1:n, 1:m) = DZERO
    DO i = 1, m
      lambda_i = w(i)
      DO j = 1, m
        IF (i /= j) THEN
          numer = DZERO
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

  DEALLOCATE(B_orig, ad_full, bd_full, dA_v, dB_v, B_v, vBv_vec, Fmat)

END SUBROUTINE DSPGVX_DV
