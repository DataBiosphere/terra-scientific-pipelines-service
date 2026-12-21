package bio.terra.pipelines.controller;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.verifyNoInteractions;
import static org.mockito.Mockito.when;
import static org.springframework.test.web.servlet.request.MockMvcRequestBuilders.get;
import static org.springframework.test.web.servlet.result.MockMvcResultMatchers.*;

import bio.terra.common.exception.BadRequestException;
import bio.terra.pipelines.app.components.TemplateResolvers;
import bio.terra.pipelines.app.configuration.internal.OidcConfiguration;
import bio.terra.pipelines.app.configuration.internal.PipelinesSpringConfiguration;
import bio.terra.pipelines.app.controller.GlobalExceptionHandler;
import bio.terra.pipelines.app.controller.PublicApiController;
import bio.terra.pipelines.generated.model.ApiVersionProperties;
import bio.terra.pipelines.service.PauseService;
import bio.terra.pipelines.service.StatusService;
import bio.terra.pipelines.testutils.BaseTest;
import com.fasterxml.jackson.databind.ObjectMapper;
import java.util.Set;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.extension.ExtendWith;
import org.springframework.beans.factory.annotation.Autowired;
import org.springframework.boot.test.autoconfigure.web.servlet.WebMvcTest;
import org.springframework.boot.test.context.TestConfiguration;
import org.springframework.context.annotation.Bean;
import org.springframework.dao.DataAccessResourceFailureException;
import org.springframework.test.context.ContextConfiguration;
import org.springframework.test.context.bean.override.mockito.MockitoBean;
import org.springframework.test.context.junit.jupiter.SpringExtension;
import org.springframework.test.json.JsonCompareMode;
import org.springframework.test.web.servlet.MockMvc;
import org.springframework.test.web.servlet.MvcResult;

@ExtendWith(SpringExtension.class)
@ContextConfiguration(
    classes = {
      PublicApiController.class,
      TemplateResolvers.class,
      GlobalExceptionHandler.class,
      PublicApiControllerTest.TestJacksonConfiguration.class
    })
@WebMvcTest
class PublicApiControllerTest extends BaseTest {

  @Autowired private MockMvc mockMvc;
  @Autowired private ObjectMapper objectMapper;

  @MockitoBean private ApiVersionProperties versionProperties;
  @MockitoBean private StatusService statusService;
  @MockitoBean private PauseService pauseService;
  @MockitoBean private OidcConfiguration oidcConfiguration;

  @TestConfiguration
  static class TestJacksonConfiguration {
    @Bean
    ObjectMapper objectMapper() {
      return new PipelinesSpringConfiguration().objectMapper();
    }
  }

  @BeforeEach
  void setup() {
    when(oidcConfiguration.clientId()).thenReturn("test_client_id");
    when(oidcConfiguration.authorityEndpoint()).thenReturn("test_authority_endpoint");
    when(oidcConfiguration.tokenEndpoint()).thenReturn("test_token_endpoint");
  }

  @Test
  void testStatus() throws Exception {
    when(statusService.getCurrentStatus()).thenReturn(true);
    for (boolean paused : new boolean[] {false, true}) {
      when(pauseService.isPaused()).thenReturn(paused);
      this.mockMvc
          .perform(get("/status"))
          .andExpect(status().isOk())
          .andExpect(content().contentTypeCompatibleWith("application/json"))
          .andExpect(jsonPath("$.paused").value(paused));
    }
  }

  @Test
  void testStatusNotOk() throws Exception {
    when(statusService.getCurrentStatus()).thenReturn(false);
    this.mockMvc
        .perform(get("/status"))
        .andExpect(status().isServiceUnavailable())
        .andExpect(content().string(""));
    verifyNoInteractions(pauseService);
  }

  @Test
  void testStatusWhenPauseStateCannotBeRead() throws Exception {
    when(statusService.getCurrentStatus()).thenReturn(true);
    when(pauseService.isPaused())
        .thenThrow(new DataAccessResourceFailureException("database down"));
    this.mockMvc
        .perform(get("/status"))
        .andExpect(status().isOk())
        .andExpect(content().contentTypeCompatibleWith("application/json"))
        .andExpect(content().json("{}", JsonCompareMode.STRICT));
  }

  @Test
  void testStatusSerializationDoesNotChangeOtherModels() throws Exception {
    assertEquals("{}", objectMapper.writeValueAsString(new ApiVersionProperties()));
  }

  @Test
  void testVersion() throws Exception {
    String gitTag = "0.1.0";
    String gitHash = "abc1234";
    String github = "https://github.com/DataBiosphere/terra-policy-service/tree/0.0.0";
    String build = "0.1.0";

    when(versionProperties.getGitTag()).thenReturn(gitTag);
    when(versionProperties.getGitHash()).thenReturn(gitHash);
    when(versionProperties.getGithub()).thenReturn(github);
    when(versionProperties.getBuild()).thenReturn(build);

    this.mockMvc
        .perform(get("/version"))
        .andExpect(status().isOk())
        .andExpect(jsonPath("$.gitTag").value(gitTag))
        .andExpect(jsonPath("$.gitHash").value(gitHash))
        .andExpect(jsonPath("$.github").value(github))
        .andExpect(jsonPath("$.build").value(build));
  }

  private static final String EXPECTED_CSP_HEADER =
      "default-src 'self'; script-src 'self'; img-src 'self' data:; style-src 'self'; "
          + "connect-src 'self' https://*.b2clogin.com; form-action 'none'; frame-ancestors 'none';";

  @Test
  void testGetSwagger() throws Exception {
    var swaggerPaths = Set.of("/", "/index.html", "/swagger-ui.html");
    for (var path : swaggerPaths) {
      this.mockMvc
          .perform(get(path))
          .andExpect(status().isOk())
          .andExpect(model().attributeExists("clientId"))
          .andExpect(header().string("Content-Security-Policy", EXPECTED_CSP_HEADER));
    }
  }

  @Test
  void testGetDocsTermsOfService() throws Exception {
    MvcResult result =
        this.mockMvc
            .perform(get("/docs").param("docType", "termsOfService"))
            .andExpect(status().isOk())
            .andReturn();

    String response = result.getResponse().getContentAsString();
    assertTrue(response.contains("Terms of Service"));
  }

  @Test
  void testGetDocsAcceptableUsePolicy() throws Exception {
    MvcResult result =
        this.mockMvc
            .perform(get("/docs").param("docType", "acceptableUsePolicy"))
            .andExpect(status().isOk())
            .andReturn();

    String response = result.getResponse().getContentAsString();
    assertTrue(response.contains("Acceptable Uses"));
  }

  @Test
  void testGetDocsInvalidDocType() throws Exception {
    this.mockMvc
        .perform(get("/docs").param("docType", "invalidDocType"))
        .andExpect(status().isBadRequest())
        .andExpect(
            result -> assertInstanceOf(BadRequestException.class, result.getResolvedException()));
  }

  @Test
  void testGetOpenApiYaml() throws Exception {
    this.mockMvc
        .perform(get("/openapi.yml"))
        .andExpect(status().isOk())
        .andExpect(model().attributeExists("authorityEndpoint"))
        .andExpect(model().attributeExists("tokenEndpoint"))
        .andExpect(header().string("Content-Security-Policy", EXPECTED_CSP_HEADER));
  }
}
