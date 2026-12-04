package bio.terra.pipelines.app.controller;

import bio.terra.common.exception.BadRequestException;
import bio.terra.common.iam.SamUser;
import bio.terra.common.iam.SamUserFactory;
import bio.terra.pipelines.app.configuration.external.SamConfiguration;
import bio.terra.pipelines.common.utils.PipelinesEnum;
import bio.terra.pipelines.common.utils.QuotaAllocationSourceEnum;
import bio.terra.pipelines.db.entities.QuotaAllocation;
import bio.terra.pipelines.db.entities.ServiceState;
import bio.terra.pipelines.dependencies.sam.SamService;
import bio.terra.pipelines.generated.api.AdminApi;
import bio.terra.pipelines.generated.model.*;
import bio.terra.pipelines.model.Pipeline;
import bio.terra.pipelines.model.UserQuotaTotals;
import bio.terra.pipelines.notifications.NotificationService;
import bio.terra.pipelines.service.PauseService;
import bio.terra.pipelines.service.PipelinesService;
import bio.terra.pipelines.service.QuotasService;
import io.swagger.annotations.Api;
import jakarta.servlet.http.HttpServletRequest;
import java.util.List;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import org.springframework.beans.factory.annotation.Autowired;
import org.springframework.http.HttpStatus;
import org.springframework.http.ResponseEntity;
import org.springframework.stereotype.Controller;

/** Admin controller */
@Controller
@Api(tags = {"admin"})
public class AdminApiController implements AdminApi {
  private final SamConfiguration samConfiguration;
  private final SamUserFactory samUserFactory;
  private final HttpServletRequest request;
  private final PipelinesService pipelinesService;
  private final SamService samService;
  private final QuotasService quotasService;
  private final NotificationService notificationService;
  private final PauseService pauseService;

  @Autowired
  public AdminApiController(
      SamConfiguration samConfiguration,
      SamUserFactory samUserFactory,
      HttpServletRequest request,
      PipelinesService pipelinesService,
      SamService samService,
      QuotasService quotasService,
      NotificationService notificationService,
      PauseService pauseService) {
    this.samConfiguration = samConfiguration;
    this.samUserFactory = samUserFactory;
    this.request = request;
    this.pipelinesService = pipelinesService;
    this.samService = samService;
    this.quotasService = quotasService;
    this.notificationService = notificationService;
    this.pauseService = pauseService;
  }

  private static final Logger logger = LoggerFactory.getLogger(AdminApiController.class);

  private SamUser getAuthenticatedInfo() {
    return samUserFactory.from(request, samConfiguration.baseUri());
  }

  @Override
  public ResponseEntity<ApiAdminPipeline> getPipeline(
      String pipelineName, Integer pipelineVersion) {
    final SamUser authedUser = getAuthenticatedInfo();
    samService.checkAdminAuthz(authedUser);
    PipelinesEnum validatedPipelineName =
        PipelineApiUtils.validatePipelineName(pipelineName, logger);
    // admin users can see hidden pipelines
    Pipeline pipeline = pipelinesService.getPipeline(validatedPipelineName, pipelineVersion, true);
    return new ResponseEntity<>(pipelineToApiAdminPipeline(pipeline), HttpStatus.OK);
  }

  @Override
  public ResponseEntity<ApiAdminPipeline> updatePipeline(
      String pipelineName, Integer pipelineVersion, ApiUpdatePipelineRequestBody body) {
    final SamUser authedUser = getAuthenticatedInfo();
    samService.checkAdminAuthz(authedUser);
    PipelinesEnum validatedPipelineName =
        PipelineApiUtils.validatePipelineName(pipelineName, logger);
    String workspaceBillingProject = body.getWorkspaceBillingProject();
    String workspaceName = body.getWorkspaceName();
    String toolVersion = body.getToolVersion();
    Boolean hidePipeline = body.isIsHidden();
    Pipeline updatedPipeline =
        pipelinesService.adminUpdatePipelineWorkspace(
            validatedPipelineName,
            pipelineVersion,
            hidePipeline,
            workspaceBillingProject,
            workspaceName,
            toolVersion);
    return new ResponseEntity<>(pipelineToApiAdminPipeline(updatedPipeline), HttpStatus.OK);
  }

  @Override
  public ResponseEntity<ApiAdminPauseStateResponse> getPauseState() {
    // check if caller is an admin
    final SamUser authedUser = getAuthenticatedInfo();
    samService.checkAdminAuthz(authedUser);

    ServiceState serviceState = pauseService.getServiceState();

    return new ResponseEntity<>(
        serviceStateToApiAdminPauseStateResponse(serviceState), HttpStatus.OK);
  }

  @Override
  public ResponseEntity<ApiAdminPauseStateResponse> updatePauseState(
      ApiUpdatePauseStateRequestBody body) {
    // check if caller is an admin
    final SamUser authedUser = getAuthenticatedInfo();
    samService.checkAdminAuthz(authedUser);

    Boolean paused = body.isPaused();
    if (paused == null) {
      throw new BadRequestException("paused must be specified");
    }

    ServiceState updatedState = pauseService.setPaused(paused);

    return new ResponseEntity<>(
        serviceStateToApiAdminPauseStateResponse(updatedState), HttpStatus.OK);
  }

  @Override
  public ResponseEntity<ApiAdminGetQuotaResponseV3> getQuotaForPipelineAndUserV3(
      String pipelineName, String userEmail) {
    // check if caller is an admin
    final SamUser authedUser = getAuthenticatedInfo();
    samService.checkAdminAuthz(authedUser);

    PipelinesEnum validatedPipelineName =
        PipelineApiUtils.validatePipelineName(pipelineName, logger);

    // get userId from Sam using the email address and throw not found error
    // if the user doesn't exist in Sam
    String userId = samService.getUserIdFromEmailAdmin(authedUser, userEmail);

    List<QuotaAllocation> allocations =
        quotasService.getAllQuotaAllocationsForUserAndPipeline(userId, validatedPipelineName);

    // if no allocations exist for this user/pipeline, create an empty QuotaTotals object
    // otherwise, fetch the user's quota totals for that pipeline
    UserQuotaTotals quotaTotals;
    if (allocations.isEmpty()) {
      quotaTotals = new UserQuotaTotals(0, 0);
    } else {
      quotaTotals = quotasService.getQuotaTotalsForUserAndPipeline(userId, validatedPipelineName);
    }

    return new ResponseEntity<>(
        toApiAdminGetQuotaResponseV3(
            userId, userEmail, validatedPipelineName, quotaTotals, allocations),
        HttpStatus.OK);
  }

  @Override
  public ResponseEntity<ApiAdminUpdateQuotaResponse> allocateQuotaForPipelineAndUser(
      String pipelineName, String userEmail, ApiAdminAllocateQuotaRequestBody body) {
    // check if caller is an admin
    final SamUser authedAdminCaller = getAuthenticatedInfo();
    samService.checkAdminAuthz(authedAdminCaller);

    PipelinesEnum validatedPipelineName =
        PipelineApiUtils.validatePipelineName(pipelineName, logger);

    // get userId from Sam using the email address and throw not found error
    // if the user doesn't exist in Sam
    String targetUserId = samService.getUserIdFromEmailAdmin(authedAdminCaller, userEmail);

    // validate the amount
    int amount = body.getAmount();
    if (amount <= 0) {
      throw new BadRequestException(
          "Quota amount to allocate must be greater than 0, was %d".formatted(amount));
    }

    // validate that notifyUser was provided in the request body
    validateNotifyUserProvided(body.isNotifyUser());

    QuotaAllocationSourceEnum quotaSource =
        QuotaAllocationSourceEnum.valueOf(body.getQuotaSource().toString());

    // allocate the quota for the user/pipeline and fetch the user's quota totals for that pipeline
    QuotaAllocation newAllocation =
        quotasService.allocateQuotaForUserAndPipeline(
            targetUserId, validatedPipelineName, quotaSource, amount, body.getComments());

    UserQuotaTotals quotaTotals =
        quotasService.getQuotaTotalsForUserAndPipeline(targetUserId, validatedPipelineName);

    // if requested, send email notification to the user about the quota allocation.
    // The quota consumed is unchanged by an allocation, so the previous and new consumed values
    // are the same.
    if (body.isNotifyUser()) {
      UserQuotaTotals previousQuotaTotals =
          new UserQuotaTotals(quotaTotals.totalAllocated() - amount, quotaTotals.totalConsumed());
      notificationService.sendAdminQuotaAllocationNotification(
          targetUserId, validatedPipelineName, previousQuotaTotals, quotaTotals);
    }

    return new ResponseEntity<>(
        toApiAdminUpdateQuotaResponseV3(
            targetUserId, userEmail, validatedPipelineName, quotaTotals, List.of(newAllocation)),
        HttpStatus.OK);
  }

  @Override
  public ResponseEntity<ApiAdminUpdateQuotaResponse> updateQuotaForPipelineAndUser(
      String pipelineName, String userEmail, ApiAdminUpdateQuotaRequestBody body) {
    // check if caller is an admin
    final SamUser authedAdminCaller = getAuthenticatedInfo();
    samService.checkAdminAuthz(authedAdminCaller);

    PipelinesEnum validatedPipelineName =
        PipelineApiUtils.validatePipelineName(pipelineName, logger);

    // get userId from Sam using the email address and throw not found error
    // if the user doesn't exist in Sam
    String targetUserId = samService.getUserIdFromEmailAdmin(authedAdminCaller, userEmail);

    // validate that notifyUser was provided in the request body
    validateNotifyUserProvided(body.isNotifyUser());

    int amount = body.getAmount();

    // check if user has enough quota remaining to consume the requested amount
    UserQuotaTotals quotaTotals =
        quotasService.getQuotaTotalsForUserAndPipeline(targetUserId, validatedPipelineName);
    int quotaRemaining = quotaTotals.totalAllocated() - quotaTotals.totalConsumed();
    if (amount > quotaRemaining) {
      throw new BadRequestException(
          "Quota amount to consume (%d) exceeds remaining quota (%d) for user %s and pipeline %s"
              .formatted(
                  amount, quotaRemaining, userEmail, validatedPipelineName.getLowerCaseValue()));
    }

    // consume the quota for the user/pipeline and fetch the affected allocations
    List<QuotaAllocation> affectedAllocations =
        quotasService.manuallyConsumeQuotaForUserAndPipeline(
            targetUserId, validatedPipelineName, amount, body.getComments());

    // fetch the user's updated quota totals for that pipeline
    UserQuotaTotals updatedQuotaTotals =
        quotasService.getQuotaTotalsForUserAndPipeline(targetUserId, validatedPipelineName);

    // if requested, send email notification to the user about the quota change.
    // quotaTotals was fetched before the consumption, so it holds the previous totals.
    // The quota limit is unchanged by a consumption, so the previous and new limits are the same.
    if (body.isNotifyUser()) {
      notificationService.sendAdminManualQuotaConsumptionNotification(
          targetUserId, validatedPipelineName, quotaTotals, updatedQuotaTotals);
    }

    return new ResponseEntity<>(
        toApiAdminUpdateQuotaResponseV3(
            targetUserId,
            userEmail,
            validatedPipelineName,
            updatedQuotaTotals,
            affectedAllocations),
        HttpStatus.OK);
  }

  public ApiAdminPipeline pipelineToApiAdminPipeline(Pipeline pipeline) {
    return new ApiAdminPipeline()
        .pipelineName(pipeline.getName().getLowerCaseValue())
        .pipelineVersion(pipeline.getVersion())
        .isHidden(pipeline.isHidden())
        .displayName(pipeline.getDisplayName())
        .description(pipeline.getDescription())
        .workspaceBillingProject(pipeline.getWorkspaceBillingProject())
        .workspaceName(pipeline.getWorkspaceName())
        .workspaceStorageContainerName(pipeline.getWorkspaceStorageContainerName())
        .workspaceGoogleProject(pipeline.getWorkspaceGoogleProject())
        .toolVersion(pipeline.getToolVersion())
        .updated(pipeline.getUpdated().toString());
  }

  /**
   * Convert a ServiceState object to an ApiAdminPauseStateResponse object.
   *
   * @param serviceState The ServiceState object to convert.
   * @return An ApiAdminPauseStateResponse object representing the same pause state information.
   */
  public ApiAdminPauseStateResponse serviceStateToApiAdminPauseStateResponse(
      ServiceState serviceState) {
    return new ApiAdminPauseStateResponse()
        .paused(serviceState.isPaused())
        .updated(serviceState.getUpdated().toString());
  }

  /**
   * Convert quota totals and the allocations affected by an update (allocate or consume) to an
   * ApiAdminUpdateQuotaResponse object.
   *
   * @param userId The Sam user id of the user whose quota was updated.
   * @param userEmail The email of the user whose quota was updated.
   * @param pipelineName The pipeline the quota applies to.
   * @param quotaTotals The user's aggregate quota totals after the update.
   * @param allocations The allocations created (POST) or consumed from (PATCH) by the update.
   * @return An ApiAdminUpdateQuotaResponse containing the updated quota information.
   */
  private ApiAdminUpdateQuotaResponse toApiAdminUpdateQuotaResponseV3(
      String userId,
      String userEmail,
      PipelinesEnum pipelineName,
      UserQuotaTotals quotaTotals,
      List<QuotaAllocation> allocations) {
    return new ApiAdminUpdateQuotaResponse()
        .userEmail(userEmail)
        .userId(userId)
        .pipelineName(pipelineName.getLowerCaseValue())
        .quotaLimit(quotaTotals.totalAllocated())
        .quotaConsumed(quotaTotals.totalConsumed())
        .quotaRemaining(quotaTotals.totalAllocated() - quotaTotals.totalConsumed())
        .allocations(allocations.stream().map(this::toApiQuotaAllocation).toList());
  }

  /**
   * Convert a QuotaAllocation object to an ApiQuotaAllocation object.
   *
   * @param allocation The QuotaAllocation object to convert.
   * @return An ApiQuotaAllocation object representing the same allocation information.
   */
  private ApiQuotaAllocation toApiQuotaAllocation(QuotaAllocation allocation) {
    return new ApiQuotaAllocation()
        .allocationId(allocation.getId())
        .quotaSource(ApiQuotaAllocationSource.valueOf(allocation.getQuotaSource().toString()))
        .quotaAllocated(allocation.getQuotaAllocated())
        .quotaConsumed(allocation.getQuotaConsumed())
        .quotaStatus(
            ApiQuotaAllocation.QuotaStatusEnum.valueOf(allocation.getQuotaStatus().toString()))
        .comments(allocation.getComments())
        .created(allocation.getCreated().toString())
        .updated(allocation.getUpdated().toString());
  }

  /** Convert user and quota information to an ApiAdminGetQuotaResponseV3 object. */
  private ApiAdminGetQuotaResponseV3 toApiAdminGetQuotaResponseV3(
      String userId,
      String userEmail,
      PipelinesEnum pipelineName,
      UserQuotaTotals quotaTotals,
      List<QuotaAllocation> allocations) {
    return new ApiAdminGetQuotaResponseV3()
        .userEmail(userEmail)
        .userId(userId)
        .pipelineName(pipelineName.getLowerCaseValue())
        .quotaLimit(quotaTotals.totalAllocated())
        .quotaConsumed(quotaTotals.totalConsumed())
        .quotaRemaining(quotaTotals.totalAllocated() - quotaTotals.totalConsumed())
        .allocations(allocations.stream().map(this::toApiQuotaAllocation).toList());
  }

  /**
   * Validate that notifyUser was provided in the request body. notifyUser is a required field in
   * the API spec, but the generated isNotifyUser() getter returns Boolean (not primitive boolean),
   * which Hibernate Validator does not treat as a bean getter, so its @NotNull is not enforced by
   * bean validation and has to be checked manually in the controller.
   *
   * @param notifyUser the notifyUser value from the request body
   * @throws BadRequestException if notifyUser is null
   */
  private void validateNotifyUserProvided(Boolean notifyUser) {
    if (notifyUser == null) {
      throw new BadRequestException("notifyUser must not be null");
    }
  }
}
