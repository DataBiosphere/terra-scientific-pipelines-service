package bio.terra.pipelines.controller;

import static bio.terra.pipelines.app.controller.ServicePausedInterceptor.SERVICE_PAUSED_ERROR_TYPE;
import static bio.terra.pipelines.app.controller.ServicePausedInterceptor.SERVICE_PAUSED_MESSAGE;
import static bio.terra.pipelines.testutils.MockMvcUtils.getTestPipeline;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.ArgumentMatchers.anyBoolean;
import static org.mockito.ArgumentMatchers.anyInt;
import static org.mockito.ArgumentMatchers.anyString;
import static org.mockito.ArgumentMatchers.eq;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.verifyNoInteractions;
import static org.mockito.Mockito.when;
import static org.springframework.test.web.servlet.request.MockMvcRequestBuilders.get;
import static org.springframework.test.web.servlet.request.MockMvcRequestBuilders.patch;
import static org.springframework.test.web.servlet.request.MockMvcRequestBuilders.post;
import static org.springframework.test.web.servlet.result.MockMvcResultMatchers.content;
import static org.springframework.test.web.servlet.result.MockMvcResultMatchers.status;

import bio.terra.common.iam.BearerTokenFactory;
import bio.terra.common.iam.SamUser;
import bio.terra.common.iam.SamUserFactory;
import bio.terra.pipelines.app.configuration.external.IngressConfiguration;
import bio.terra.pipelines.app.configuration.external.SamConfiguration;
import bio.terra.pipelines.app.configuration.internal.OidcConfiguration;
import bio.terra.pipelines.app.configuration.internal.PipelineConfigurations;
import bio.terra.pipelines.app.configuration.internal.WebMvcConfiguration;
import bio.terra.pipelines.app.controller.AdminApiController;
import bio.terra.pipelines.app.controller.GlobalExceptionHandler;
import bio.terra.pipelines.app.controller.PipelineRunsApiController;
import bio.terra.pipelines.app.controller.PublicApiController;
import bio.terra.pipelines.app.controller.ServicePausedInterceptor;
import bio.terra.pipelines.common.utils.CommonPipelineRunStatusEnum;
import bio.terra.pipelines.common.utils.PipelinesEnum;
import bio.terra.pipelines.db.entities.PipelineRun;
import bio.terra.pipelines.db.entities.ServiceState;
import bio.terra.pipelines.dependencies.sam.SamService;
import bio.terra.pipelines.dependencies.stairway.JobService;
import bio.terra.pipelines.generated.model.ApiErrorReport;
import bio.terra.pipelines.model.Pipeline;
import bio.terra.pipelines.notifications.NotificationService;
import bio.terra.pipelines.service.DataDeliveryService;
import bio.terra.pipelines.service.DownloadCallCounterService;
import bio.terra.pipelines.service.PauseService;
import bio.terra.pipelines.service.PipelineInputsOutputsService;
import bio.terra.pipelines.service.PipelineRunsService;
import bio.terra.pipelines.service.PipelinesService;
import bio.terra.pipelines.service.QuotasService;
import bio.terra.pipelines.service.StatusService;
import bio.terra.pipelines.testutils.MockMvcUtils;
import bio.terra.pipelines.testutils.TestUtils;
import com.fasterxml.jackson.core.JsonProcessingException;
import com.fasterxml.jackson.databind.ObjectMapper;
import jakarta.servlet.http.HttpServletRequest;
import java.time.Instant;
import java.util.HashMap;
import java.util.Map;
import java.util.UUID;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.springframework.beans.factory.annotation.Autowired;
import org.springframework.boot.test.autoconfigure.web.servlet.WebMvcTest;
import org.springframework.http.HttpHeaders;
import org.springframework.http.MediaType;
import org.springframework.test.context.ContextConfiguration;
import org.springframework.test.context.bean.override.mockito.MockitoBean;
import org.springframework.test.web.servlet.MockMvc;
import org.springframework.test.web.servlet.MvcResult;

/**
 * Tests the pause gate end to end through MockMvc, with {@link WebMvcConfiguration} registering
 * {@link ServicePausedInterceptor} exactly as it does at runtime.
 *
 * <p>Unlike the other controller tests, this one deliberately loads {@code WebMvcConfiguration} so
 * the interceptor is in the chain. The other controller tests do not, which is why they are
 * unaffected by the gate.
 */
@ContextConfiguration(
    classes = {
      PipelineRunsApiController.class,
      PublicApiController.class,
      AdminApiController.class,
      GlobalExceptionHandler.class,
      WebMvcConfiguration.class,
      ServicePausedInterceptor.class
    })
@WebMvcTest
class ServicePausedInterceptorTest {
  @MockitoBean PauseService pauseServiceMock;
  @MockitoBean PipelinesService pipelinesServiceMock;
  @MockitoBean PipelineRunsService pipelineRunsServiceMock;
  @MockitoBean PipelineInputsOutputsService pipelineInputsOutputsServiceMock;
  @MockitoBean QuotasService quotasServiceMock;
  @MockitoBean DataDeliveryService dataDeliveryServiceMock;
  @MockitoBean DownloadCallCounterService downloadCallCounterServiceMock;
  @MockitoBean JobService jobServiceMock;
  @MockitoBean SamService samServiceMock;
  @MockitoBean SamUserFactory samUserFactoryMock;
  @MockitoBean BearerTokenFactory bearerTokenFactory;
  @MockitoBean SamConfiguration samConfiguration;
  @MockitoBean IngressConfiguration ingressConfiguration;
  @MockitoBean PipelineConfigurations pipelineConfigurations;
  @MockitoBean NotificationService notificationService;
  @MockitoBean StatusService statusServiceMock;
  @MockitoBean OidcConfiguration oidcConfiguration;
  @MockitoBean bio.terra.pipelines.generated.model.ApiVersionProperties versionProperties;

  @Autowired private MockMvc mockMvc;
  @Autowired private ObjectMapper objectMapper;

  private final SamUser testUser = MockMvcUtils.TEST_SAM_USER;
  private final UUID newJobId = TestUtils.TEST_NEW_UUID;
  private final Instant createdTime = Instant.now();
  private final Instant updatedTime = Instant.now();
  private final Long userDataTtlDays = 8L;
  private final Pipeline testPipeline = getTestPipeline();

  private static final String PREPARE_PATH = "/api/pipelineruns/v3/prepare";
  private static final String START_PATH = "/api/pipelineruns/v1/start";

  @BeforeEach
  void beforeEach() {
    when(samConfiguration.baseUri()).thenReturn("baseSamUri");
    when(ingressConfiguration.getDomainName()).thenReturn(TestUtils.TEST_DOMAIN);
    when(samUserFactoryMock.from(any(HttpServletRequest.class), eq("baseSamUri")))
        .thenReturn(testUser);
    when(samServiceMock.isAdmin(testUser)).thenReturn(false);
    when(pipelinesServiceMock.getPipeline(any(PipelinesEnum.class), anyInt(), anyBoolean()))
        .thenReturn(testPipeline);
    when(pipelinesServiceMock.getPipelineByPipelineKey(anyString(), eq(true)))
        .thenReturn(testPipeline);
    when(pipelineRunsServiceMock.getPipelineRun(any(UUID.class), anyString()))
        .thenReturn(getPipelineRunWithStatus(CommonPipelineRunStatusEnum.PREPARING));

    PipelineConfigurations.PipelinesCommonConfiguration pipelinesCommonConfiguration =
        mock(PipelineConfigurations.PipelinesCommonConfiguration.class);
    when(pipelineConfigurations.getCommon()).thenReturn(pipelinesCommonConfiguration);
    when(pipelinesCommonConfiguration.getUserDataTtlDays()).thenReturn(userDataTtlDays);
  }

  @Nested
  @DisplayName("gated endpoints while paused")
  class GatedEndpointsWhilePaused {

    @BeforeEach
    void pause() {
      when(pauseServiceMock.isPaused()).thenReturn(true);
    }

    @Test
    void prepareIsRejectedWithServicePaused() throws Exception {
      MvcResult result =
          mockMvc
              .perform(
                  post(PREPARE_PATH)
                      .contentType(MediaType.APPLICATION_JSON)
                      .content(preparePostBody()))
              .andExpect(status().isServiceUnavailable())
              .andExpect(content().contentType(MediaType.APPLICATION_JSON))
              .andReturn();

      assertPausedErrorReport(result);
    }

    @Test
    void startIsRejectedWithServicePaused() throws Exception {
      MvcResult result =
          mockMvc
              .perform(
                  post(START_PATH).contentType(MediaType.APPLICATION_JSON).content(startPostBody()))
              .andExpect(status().isServiceUnavailable())
              .andExpect(content().contentType(MediaType.APPLICATION_JSON))
              .andReturn();

      assertPausedErrorReport(result);
    }

    /**
     * The gate must reject before auth, since the controllers do the Sam lookup themselves. Also
     * asserts the pause has no side effects: no run is prepared or started, and no flight
     * submitted.
     */
    @Test
    void rejectionHappensBeforeAnySamCallOrSideEffect() throws Exception {
      mockMvc
          .perform(
              post(PREPARE_PATH).contentType(MediaType.APPLICATION_JSON).content(preparePostBody()))
          .andExpect(status().isServiceUnavailable());
      mockMvc
          .perform(
              post(START_PATH).contentType(MediaType.APPLICATION_JSON).content(startPostBody()))
          .andExpect(status().isServiceUnavailable());

      verifyNoInteractions(samUserFactoryMock);
      verifyNoInteractions(samServiceMock);
      verifyNoInteractions(pipelineRunsServiceMock);
      verifyNoInteractions(quotasServiceMock);
      verifyNoInteractions(pipelineInputsOutputsServiceMock);
      verifyNoInteractions(jobServiceMock);
    }

    /** A pause is open-ended, so we deliberately do not send a Retry-After interval. */
    @Test
    void noRetryAfterHeaderIsSent() throws Exception {
      MvcResult result =
          mockMvc
              .perform(
                  post(PREPARE_PATH)
                      .contentType(MediaType.APPLICATION_JSON)
                      .content(preparePostBody()))
              .andExpect(status().isServiceUnavailable())
              .andReturn();

      assertTrue(
          result.getResponse().getHeaderNames().stream()
              .noneMatch(HttpHeaders.RETRY_AFTER::equalsIgnoreCase),
          "a pause is open-ended, so no Retry-After should be sent");
    }
  }

  @Nested
  @DisplayName("gated endpoints while not paused")
  class GatedEndpointsWhileNotPaused {

    @BeforeEach
    void resume() {
      when(pauseServiceMock.isPaused()).thenReturn(false);
    }

    @Test
    void prepareBehavesAsUsual() throws Exception {
      Map<String, Map<String, String>> uploadUrls = new HashMap<>();
      when(pipelineRunsServiceMock.preparePipelineRunV2(
              eq(testPipeline), eq(newJobId), eq(testUser), any(), anyString(), any()))
          .thenReturn(uploadUrls);

      mockMvc
          .perform(
              post(PREPARE_PATH).contentType(MediaType.APPLICATION_JSON).content(preparePostBody()))
          .andExpect(status().isOk());

      verify(pipelineRunsServiceMock)
          .preparePipelineRunV2(
              eq(testPipeline), eq(newJobId), eq(testUser), any(), anyString(), any());
    }

    @Test
    void startBehavesAsUsual() throws Exception {
      // we only care that the gate let the request reach the controller, which then does its own
      // Sam lookup and run lookup; the full happy path is covered in PipelineRunsApiControllerTest
      mockMvc
          .perform(
              post(START_PATH).contentType(MediaType.APPLICATION_JSON).content(startPostBody()))
          .andExpect(res -> assertNotEquals(503, res.getResponse().getStatus()));

      verify(pipelineRunsServiceMock).startPipelineRun(testPipeline, newJobId, testUser);
    }
  }

  @Nested
  @DisplayName("ungated endpoints while paused")
  class UngatedEndpointsWhilePaused {

    @BeforeEach
    void pause() {
      when(pauseServiceMock.isPaused()).thenReturn(true);
    }

    @Test
    void statusIsUnaffected() throws Exception {
      when(statusServiceMock.getCurrentStatus()).thenReturn(true);
      mockMvc.perform(get("/status")).andExpect(status().isOk());
    }

    @Test
    void versionIsUnaffected() throws Exception {
      when(versionProperties.getGitTag()).thenReturn("0.1.0");
      when(versionProperties.getGitHash()).thenReturn("abc1234");
      when(versionProperties.getGithub()).thenReturn("https://github.com/example/example");
      when(versionProperties.getBuild()).thenReturn("0.1.0");
      mockMvc.perform(get("/version")).andExpect(status().isOk());
    }

    /** Admin endpoints must stay reachable, otherwise the pause could not be cleared. */
    @Test
    void adminPauseEndpointsAreUnaffected() throws Exception {
      when(samServiceMock.isAdmin(testUser)).thenReturn(true);
      when(pauseServiceMock.getServiceState()).thenReturn(serviceState(true));
      when(pauseServiceMock.setPaused(false)).thenReturn(serviceState(false));

      mockMvc.perform(get("/api/admin/v1/pause")).andExpect(status().isOk());
      mockMvc
          .perform(
              patch("/api/admin/v1/pause")
                  .contentType(MediaType.APPLICATION_JSON)
                  .content("{\"paused\": false}"))
          .andExpect(status().isOk());
    }

    @Test
    void resultIsUnaffected() throws Exception {
      when(pipelineRunsServiceMock.getPipelineRun(newJobId, testUser.getSubjectId()))
          .thenReturn(getPipelineRunWithStatus(CommonPipelineRunStatusEnum.PREPARING));

      // PREPARING yields a 400 from the controller; the point is that it reached the controller
      // rather than being short-circuited by the gate
      mockMvc
          .perform(get("/api/pipelineruns/v3/result/%s".formatted(newJobId)))
          .andExpect(status().isBadRequest())
          .andExpect(res -> assertNotEquals(503, res.getResponse().getStatus()));

      verify(pipelineRunsServiceMock).getPipelineRun(newJobId, testUser.getSubjectId());
    }

    @Test
    void signedUrlGenerationIsUnaffected() throws Exception {
      PipelineRun pipelineRun = getPipelineRunWithStatus(CommonPipelineRunStatusEnum.SUCCEEDED);
      when(pipelineRunsServiceMock.getPipelineRun(newJobId, testUser.getSubjectId()))
          .thenReturn(pipelineRun);
      when(pipelineInputsOutputsServiceMock.generatePipelineRunOutputSignedUrls(pipelineRun))
          .thenReturn(new HashMap<>());

      mockMvc
          .perform(get("/api/pipelineruns/v2/result/%s/output/signed-urls".formatted(newJobId)))
          .andExpect(status().isOk());
    }

    @Test
    void dataDeliveryIsUnaffected() throws Exception {
      PipelineRun pipelineRun = getPipelineRunWithStatus(CommonPipelineRunStatusEnum.SUCCEEDED);
      UUID deliveryJobId = UUID.randomUUID();
      when(pipelineRunsServiceMock.getPipelineRun(newJobId, testUser.getSubjectId()))
          .thenReturn(pipelineRun);
      when(pipelineRunsServiceMock.submitDataDeliveryFlight(
              eq(pipelineRun), any(UUID.class), eq("gs://bucket/path"), eq(testUser)))
          .thenReturn(deliveryJobId);

      mockMvc
          .perform(
              post("/api/pipelineruns/v1/result/%s/output/deliver-to-cloud".formatted(newJobId))
                  .contentType(MediaType.APPLICATION_JSON)
                  .content("{\"destinationGcsPath\": \"gs://bucket/path\"}"))
          .andExpect(status().isAccepted());

      verify(pipelineRunsServiceMock)
          .submitDataDeliveryFlight(
              eq(pipelineRun), any(UUID.class), eq("gs://bucket/path"), eq(testUser));
    }
  }

  @Nested
  @DisplayName("fail open")
  class FailOpen {

    /** A broken pause-state read must not take the service down. */
    @Test
    void gatedEndpointPassesThroughWhenPauseStateCannotBeRead() throws Exception {
      when(pauseServiceMock.isPaused())
          .thenThrow(new RuntimeException("could not reach the database"));

      mockMvc
          .perform(
              post(PREPARE_PATH).contentType(MediaType.APPLICATION_JSON).content(preparePostBody()))
          .andExpect(res -> assertNotEquals(503, res.getResponse().getStatus()));

      // the request reached the controller, which went on to do its own work
      verify(samUserFactoryMock).from(any(HttpServletRequest.class), eq("baseSamUri"));
      verify(pipelineRunsServiceMock)
          .preparePipelineRunV2(
              eq(testPipeline), eq(newJobId), eq(testUser), any(), anyString(), any());
    }
  }

  // support methods

  private void assertPausedErrorReport(MvcResult result) throws Exception {
    ApiErrorReport response =
        objectMapper.readValue(result.getResponse().getContentAsString(), ApiErrorReport.class);

    assertEquals(SERVICE_PAUSED_MESSAGE, response.getMessage());
    assertEquals(503, response.getStatusCode());
    assertEquals(SERVICE_PAUSED_ERROR_TYPE, response.getErrorType());
    assertTrue(response.getCauses() == null || response.getCauses().isEmpty());
  }

  private String preparePostBody() throws JsonProcessingException {
    String stringifiedInputs = MockMvcUtils.convertToJsonString(TestUtils.TEST_PIPELINE_INPUTS);
    return String.format(
        "{\"jobId\":\"%s\",\"pipelineName\":\"%s\",\"pipelineVersion\":\"%s\",\"pipelineInputs\":%s, \"description\":\"%s\", \"agreeToTerms\": true}",
        newJobId,
        PipelinesEnum.ARRAY_IMPUTATION.getLowerCaseValue(),
        TestUtils.TEST_PIPELINE_VERSION_1,
        stringifiedInputs,
        "a description");
  }

  private String startPostBody() {
    return String.format("{\"jobControl\":{\"id\":\"%s\"}}", newJobId);
  }

  private ServiceState serviceState(boolean paused) {
    ServiceState serviceState = new ServiceState();
    serviceState.setPaused(paused);
    serviceState.setUpdated(updatedTime);
    return serviceState;
  }

  private PipelineRun getPipelineRunWithStatus(CommonPipelineRunStatusEnum status) {
    return new PipelineRun(
        newJobId,
        testUser.getSubjectId(),
        TestUtils.TEST_PIPELINE_KEY_1,
        TestUtils.TEST_TOOL_VERSION_1,
        TestUtils.CONTROL_WORKSPACE_BILLING_PROJECT,
        TestUtils.CONTROL_WORKSPACE_NAME,
        TestUtils.CONTROL_WORKSPACE_CONTAINER_NAME,
        TestUtils.CONTROL_WORKSPACE_GOOGLE_PROJECT,
        createdTime,
        updatedTime,
        status,
        TestUtils.TEST_PIPELINE_DESCRIPTION_1,
        null,
        null);
  }
}
