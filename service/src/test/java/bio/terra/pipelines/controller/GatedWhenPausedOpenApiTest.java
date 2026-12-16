package bio.terra.pipelines.controller;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;

import bio.terra.pipelines.app.controller.GatedWhenPaused;
import java.io.IOException;
import java.io.InputStream;
import java.lang.reflect.Method;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.springframework.beans.factory.config.BeanDefinition;
import org.springframework.context.annotation.ClassPathScanningCandidateComponentProvider;
import org.springframework.core.io.ClassPathResource;
import org.springframework.core.type.filter.AnnotationTypeFilter;
import org.springframework.stereotype.Controller;
import org.yaml.snakeyaml.Yaml;

/**
 * Guards the gated set against drift.
 *
 * <p>The {@link GatedWhenPaused} annotation on controller methods is the single source of truth for
 * what the pause gate rejects, and {@code common/openapi.yml} is what clients are told. This test
 * fails if the two disagree in either direction, so an endpoint can only join or leave the gate as
 * a deliberate, documented change.
 *
 * <p>Matching is on the shared {@code ServiceUnavailable} response component rather than on the
 * presence of any 503, because {@code /status} returns its own unrelated 503 when the service is
 * unhealthy.
 */
class GatedWhenPausedOpenApiTest {

  private static final String CONTROLLER_PACKAGE = "bio.terra.pipelines.app.controller";
  private static final String OPENAPI_RESOURCE = "static/openapi.yml";
  private static final String SERVICE_UNAVAILABLE_REF = "#/components/responses/ServiceUnavailable";

  @Test
  @DisplayName("the gated controller methods are exactly the operations with a 503 pause response")
  void gatedSetMatchesOpenApi() throws IOException {
    Set<String> annotatedOperationIds = findAnnotatedOperationIds();
    Set<String> specGatedOperationIds = findSpecOperationIdsWithPause503();

    assertFalse(
        annotatedOperationIds.isEmpty(),
        "expected at least one @GatedWhenPaused controller method; if the gate is being removed, "
            + "remove this test deliberately");

    assertEquals(
        specGatedOperationIds,
        annotatedOperationIds,
        """
        The pause gate and common/openapi.yml have drifted apart.
        Operations with a 503 ServiceUnavailable response in the spec: %s
        Controller methods annotated @GatedWhenPaused: %s
        Gate a new endpoint by annotating its controller method AND adding
        `503: $ref: '%s'` to its operation in the spec."""
            .formatted(specGatedOperationIds, annotatedOperationIds, SERVICE_UNAVAILABLE_REF));
  }

  @Test
  @DisplayName("the ServiceUnavailable response component exists and returns an ErrorReport")
  void serviceUnavailableComponentIsWellFormed() throws IOException {
    Map<String, Object> spec = loadSpec();
    Map<String, Object> components = castToMap(spec.get("components"));
    Map<String, Object> responses = castToMap(components.get("responses"));

    Object serviceUnavailable = responses.get("ServiceUnavailable");
    assertNotNull(
        serviceUnavailable,
        "components.responses.ServiceUnavailable is what the gated operations $ref");

    Map<String, Object> content = castToMap(castToMap(serviceUnavailable).get("content"));
    Map<String, Object> json = castToMap(content.get("application/json"));
    Map<String, Object> schema = castToMap(json.get("schema"));

    assertEquals(
        "#/components/schemas/ErrorReport",
        schema.get("$ref"),
        "the pause 503 body must be in the standard ErrorReport shape");
  }

  @Test
  @DisplayName("ErrorReport carries an optional errorType so a pause 503 is distinguishable")
  void errorReportHasOptionalErrorType() throws IOException {
    Map<String, Object> spec = loadSpec();
    Map<String, Object> schemas = castToMap(castToMap(spec.get("components")).get("schemas"));
    Map<String, Object> errorReport = castToMap(schemas.get("ErrorReport"));
    Map<String, Object> properties = castToMap(errorReport.get("properties"));

    Map<String, Object> errorType = castToMap(properties.get("errorType"));
    assertEquals("string", errorType.get("type"), "errorType is deliberately an open string");

    Object required = errorReport.get("required");
    assertFalse(
        required instanceof Iterable<?> iterable && contains(iterable, "errorType"),
        "errorType must stay optional so existing ErrorReport responses are unchanged");
  }

  /**
   * The names of controller methods annotated with {@link GatedWhenPaused}. Controllers implement
   * the generated {@code *Api} interfaces, whose method names are the spec's operationIds.
   */
  private Set<String> findAnnotatedOperationIds() {
    ClassPathScanningCandidateComponentProvider scanner =
        new ClassPathScanningCandidateComponentProvider(false);
    scanner.addIncludeFilter(new AnnotationTypeFilter(Controller.class));

    Set<String> operationIds = new TreeSet<>();
    for (BeanDefinition beanDefinition : scanner.findCandidateComponents(CONTROLLER_PACKAGE)) {
      Class<?> controllerClass;
      try {
        controllerClass = Class.forName(beanDefinition.getBeanClassName());
      } catch (ClassNotFoundException e) {
        throw new IllegalStateException(
            "could not load controller " + beanDefinition.getBeanClassName(), e);
      }
      for (Method method : controllerClass.getDeclaredMethods()) {
        if (method.isAnnotationPresent(GatedWhenPaused.class)) {
          operationIds.add(method.getName());
        }
      }
    }
    return operationIds;
  }

  /** The operationIds of spec operations whose 503 response is the shared pause response. */
  private Set<String> findSpecOperationIdsWithPause503() throws IOException {
    Map<String, Object> spec = loadSpec();
    Map<String, Map<String, Object>> paths = castToMapOfMaps(spec.get("paths"));

    Set<String> operationIds = new TreeSet<>();
    paths.forEach(
        (path, pathItem) ->
            pathItem.forEach(
                (method, operation) -> {
                  if (!(operation instanceof Map<?, ?> operationMap)) {
                    return; // e.g. the shared `parameters` list on a path item
                  }
                  if (!(responseFor(operationMap, "503") instanceof Map<?, ?> response)
                      || !SERVICE_UNAVAILABLE_REF.equals(response.get("$ref"))) {
                    return;
                  }
                  Object operationId = operationMap.get("operationId");
                  if (operationId == null) {
                    throw new IllegalStateException(
                        "operation %s %s declares a pause 503 but has no operationId"
                            .formatted(method, path));
                  }
                  operationIds.add(operationId.toString());
                }));
    return operationIds;
  }

  /**
   * Looks up a response by status code. YAML parses an unquoted {@code 503:} key as an integer, so
   * check both representations rather than relying on how the spec happens to be written.
   */
  private Object responseFor(Map<?, ?> operationMap, String statusCode) {
    if (!(operationMap.get("responses") instanceof Map<?, ?> responses)) {
      return null;
    }
    Object byString = responses.get(statusCode);
    return byString != null ? byString : responses.get(Integer.valueOf(statusCode));
  }

  private boolean contains(Iterable<?> iterable, String value) {
    for (Object item : iterable) {
      if (value.equals(item)) {
        return true;
      }
    }
    return false;
  }

  private Map<String, Object> loadSpec() throws IOException {
    try (InputStream specStream = new ClassPathResource(OPENAPI_RESOURCE).getInputStream()) {
      return new Yaml().load(specStream);
    }
  }

  @SuppressWarnings("unchecked")
  private Map<String, Object> castToMap(Object value) {
    return new LinkedHashMap<>((Map<String, Object>) value);
  }

  @SuppressWarnings("unchecked")
  private Map<String, Map<String, Object>> castToMapOfMaps(Object value) {
    return new LinkedHashMap<>((Map<String, Map<String, Object>>) value);
  }
}
