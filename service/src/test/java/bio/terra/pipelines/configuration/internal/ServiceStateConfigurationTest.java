package bio.terra.pipelines.configuration.internal;

import static org.junit.jupiter.api.Assertions.assertEquals;

import bio.terra.pipelines.app.configuration.internal.ServiceStateConfiguration;
import bio.terra.pipelines.testutils.BaseEmbeddedDbTest;
import org.junit.jupiter.api.Test;
import org.springframework.beans.factory.annotation.Autowired;

class ServiceStateConfigurationTest extends BaseEmbeddedDbTest {

  @Autowired private ServiceStateConfiguration serviceStateConfiguration;

  @Test
  void verifyServiceStateConfiguration() {
    assertEquals(3L, serviceStateConfiguration.cacheTtlSeconds());
  }
}
