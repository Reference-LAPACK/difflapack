!  ZGEESX_D: Forward-mode differentiated ZGEESX (expert complex Schur)
!
!  Eigenvalue derivatives for A = VS*T*VS^H:
!    dλ_i = y_i^H * dA * x_i / (y_i^H * x_i)
!  where x_i, y_i are right/left eigenvectors of A.
!
!  =====================================================================
SUBROUTINE ZGEESX_D(jobvs, sort, select, sense, n, a, ad, lda, sdim, &
                    w, wd, vs, vsd, ldvs, rconde, rcondv, &
                    work, workd, lwork, rwork, rworkd, bwork, info)
  IMPLICIT NONE
  ! Schur vector derivatives via Sylvester equation T*P - P*T = G_lower.

  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(OUT) :: rconde, rcondv
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *)
  COMPLEX*16, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: vs(ldvs, *), vsd(ldvs, *)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8

  INTEGER :: i, j, lwmin, m_out, info2
  DOUBLE PRECISION :: diff_mag, trsyl_scale
  COMPLEX*16, ALLOCATABLE :: T_schur(:,:), VR(:,:), VL(:,:)
  COMPLEX*16, ALLOCATABLE :: XR(:,:), YL(:,:), dA_x(:), ytmp(:)
  COMPLEX*16 :: yhdax, yhx
  DOUBLE PRECISION :: rwork_trevc(2*N)
  COMPLEX*16 :: work_trevc(2*N)

  LOGICAL :: LSAME, sel_all(N)
  EXTERNAL :: ZGEESX, LSAME, ZGEMM, ZTREVC, ZTRSYL

  IF (N <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 2 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < lwmin) THEN
    INFO = -19
    RETURN
  END IF

  CALL ZGEESX(jobvs, sort, select, sense, N, A, LDA, SDIM, W, VS, LDVS, &
              RCONDE, RCONDV, WORK, LWORK, RWORK, BWORK, INFO)

  IF (INFO /= 0) RETURN

  DO i = 1, N
    WD(i) = CZERO
    DO j = 1, N
      vsd(j, i) = CZERO
    END DO
  END DO

  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -200
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(T_schur(N, N), VR(N, N), VL(N, N))
  ALLOCATE(XR(N, N), YL(N, N), dA_x(N), ytmp(N))

  DO j = 1, N
    DO i = 1, N
      T_schur(i, j) = A(i, j)
    END DO
  END DO

  sel_all = .TRUE.
  CALL ZTREVC('B', 'A', sel_all, N, T_schur, N, VL, N, VR, N, N, m_out, &
              work_trevc, rwork_trevc, info2)

  CALL ZGEMM('N', 'N', N, N, N, CONE, VS, LDVS, VR, N, CZERO, XR, N)
  CALL ZGEMM('N', 'N', N, N, N, CONE, VS, LDVS, VL, N, CZERO, YL, N)

  DO i = 1, N
    CALL ZGEMV_MANUAL(N, AD, LDA, XR(1,i), dA_x)
    yhdax = CZERO
    yhx = CZERO
    DO j = 1, N
      yhdax = yhdax + DCONJG(YL(j, i)) * dA_x(j)
      yhx = yhx + DCONJG(YL(j, i)) * XR(j, i)
    END DO
    WD(i) = yhdax / yhx
  END DO

  ! Schur vector derivatives: solve T*P - P*T = -G_lower, then dVS = VS*P
  CALL ZGEMM('N', 'N', N, N, N, CONE, AD, LDA, VS, LDVS, CZERO, XR, N)
  CALL ZGEMM('C', 'N', N, N, N, CONE, VS, LDVS, XR, N, CZERO, VR, N)

  DO j = 1, N
    DO i = 1, j
      VR(i, j) = CZERO
    END DO
    DO i = j+1, N
      VR(i, j) = -VR(i, j)
    END DO
  END DO

  CALL ZTRSYL('N', 'N', -1, N, N, A, LDA, A, LDA, VR, N, trsyl_scale, info2)

  DO j = 1, N
    VR(j, j) = CZERO
    DO i = j+1, N
      VR(i, j) = VR(i, j) / trsyl_scale
      VR(j, i) = -DCONJG(VR(i, j))
    END DO
  END DO

  CALL ZGEMM('N', 'N', N, N, N, CONE, VS, LDVS, VR, N, CZERO, VSD, LDVS)

  DEALLOCATE(T_schur, VR, VL, XR, YL, dA_x, ytmp)

CONTAINS

  SUBROUTINE ZGEMV_MANUAL(nn, AA, ldaa, xx, yy)
    INTEGER, INTENT(IN) :: nn, ldaa
    COMPLEX*16, INTENT(IN) :: AA(ldaa, *), xx(*)
    COMPLEX*16, INTENT(OUT) :: yy(*)
    INTEGER :: ii, jj
    DO ii = 1, nn
      yy(ii) = CZERO
      DO jj = 1, nn
        yy(ii) = yy(ii) + AA(ii, jj) * xx(jj)
      END DO
    END DO
  END SUBROUTINE

END SUBROUTINE ZGEESX_D
